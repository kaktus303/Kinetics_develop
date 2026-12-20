// Состояние одной траектории, продвижение времени и выбор событий.
#include "structure.hpp"
#include "globals.hpp"
#include <iostream>
#include <fstream>
#include <array>

/// Подключает общие каталоги и выделяет буфер скоростей для позиций цепи.
structure::structure(std::shared_ptr<heliset> in_heliset, std::shared_ptr<pairset> in_pairset)

{
    heliset1 = in_heliset;
    pairset1 = in_pairset;
    precomputed_codon_speeds.resize(main_sequence.length(), 1.0);
}

/// Выбирает переход по накопленной сумме нормированных вероятностей.
int structure::chooseNextState(const std::vector<double> &probabilities)
{
    if (probabilities.empty())
    {
        std::cerr << "Error: empty probability vector\n";
        return -1;
    }
    static thread_local std::mt19937 gen(std::random_device{}());

    std::uniform_real_distribution<> dis(0.0, 1.0);
    double r = dis(gen);

    double cumulative = 0.0;
    for (size_t i = 0; i < probabilities.size(); ++i)
    {
        cumulative += probabilities[i];
        if (r <= cumulative)
        {
            return i;
        }
    }

    return probabilities.size() - 1;
}

/// Генерирует время ожидания по суммарной интенсивности событий.
double structure::get_Livetime(double lambda)
{
    static thread_local std::mt19937 gen(std::random_device{}());

    std::exponential_distribution<double> dist(lambda);
    return dist(gen);
}

/// Записывает момент окончания синтеза цепи.
void print_lim_if_file(double end_time)
{
    std::ofstream file("run_info.txt", std::ios::app); // открываем в режиме добавления

    file << "\nsequence formation end = " << end_time;

    file.close(); // закрываем файл
}

/// Находит множитель кодона или возвращает единицу для неизвестного кодона.
double get_codon_speed(std::string codon)
{
    if (codon_multipliers.count(codon))
    {
        return codon_multipliers[codon];
    }
    return 1.0;
}

/// Возвращает индекс активной пары в позиции l или −1 для свободной позиции.
int structure::check_exist_pair(int l)
{
    if (l > cur_length - 1)
    {
        ++out_of_range_checks; // Выводим общий итог после параллельной секции.
    }
    else
        for (int i = 0; i < pairset1->chained_pairs[l].size(); ++i)
        {
            if (folding->exists_pairs[pairset1->chained_pairs[l][i]] == 1)
            {
                return pairset1->chained_pairs[l][i];
            }
        }
    return -1;
}

/// Определяет скорость следующего шага с учётом кодона и пар на пути рибосомы.
double structure::check_ribosom_step(int rib_end, int cur_length, bool rib_init)
{
    double k1;
    if ((rib_end + 1 <= cur_length - 1) && rib_init)
    {
        auto &cached = folding->ribosome_rate;
        if (cached && cached->start == rib_start && cached->end == rib_end && cached->chain_length == cur_length)
        {
            // Сохраняем прежний смысл диагностики у конца цепи даже при пропуске проверок.
            out_of_range_checks += cached->out_of_range_checks;
            return cached->rate;
        }

        const auto checks_before = out_of_range_checks;
        std::array<int, 3> next_pairs;
        int sum = 0.0;
        for (int i = 0; i < 3; ++i)
        {
            int pair_val = check_exist_pair(rib_end + 1 + i);
            next_pairs[i] = pair_val;
            sum += pair_val;
        }

        if (sum == -3)
        {
            k1 = 1;
        }
        else
        {
            static thread_local std::vector<bool> tls_new_exists;
            tls_new_exists = folding->exists_pairs;
            for (int i = 0; i < 3; ++i)
            {
                if (next_pairs[i] != -1)
                    tls_new_exists[next_pairs[i]] = false;
            }
            const auto &not_now_pairs = get_not_now_pairs(cur_length, rib_start, rib_end);
            int now_index = get_or_create_state(tls_new_exists, not_now_pairs, heliset1, pairset1);
            k1 = k0 * exp((folding->folding_energy - foldings_list[now_index]->folding_energy - 2700) / RT);
        }
        int codon_pos = rib_end - 14;
        double codon_mult;
        if (codon_pos >= 0 && codon_pos % 3 == 0 && codon_pos < static_cast<int>(precomputed_codon_speeds.size()))
        {
            codon_mult = precomputed_codon_speeds[codon_pos];
        }
        else
        {
            std::string codon = main_sequence.substr(codon_pos, 3);
            for (char &c : codon)
                c = std::toupper(c);
            codon_mult = get_codon_speed(codon);
        }
        double k2 = ribo_speed * codon_mult * 64;
        const double rate = k1 == 1 ? k2 : k1 * k2 / (k1 + k2);
        cached = foldings::RibosomeRate{rib_start, rib_end, cur_length, rate, out_of_range_checks - checks_before};
        return rate;
    }
    else
        return 0.0;
}

/// Кэширует запрещённые пары до изменения длины цепи или границ рибосомы.
const std::vector<int> &structure::get_not_now_pairs(int cur_length, int rib_start, int rib_end)
{
    if (cur_length == nnp_cache_cl && rib_start == nnp_cache_rs && rib_end == nnp_cache_re)
        return nnp_cache_result;

    std::vector<int> result;
    for (int i = 0; i < pairset1->pairset_size; ++i)
    {
        auto p = pairset1->get(i);

        bool blocked_by_transcription = !p->check_pair(cur_length);

        bool blocked_by_ribosome = false;
        if (rib_end >= 0)
        {
            if ((p->A >= rib_start && p->A <= rib_end) || (p->B >= rib_start && p->B <= rib_end))
            {
                blocked_by_ribosome = true;
            }
        }

        if (blocked_by_transcription || blocked_by_ribosome)
            result.push_back(i);
    }

    nnp_cache_cl = cur_length;
    nnp_cache_rs = rib_start;
    nnp_cache_re = rib_end;
    nnp_cache_result = std::move(result);
    return nnp_cache_result;
}

/// Определяет скорость синтеза с учётом длины цепи и положения шпильки.
double structure::check_grow_slow()
{
    if (cur_length >= main_sequence.length() || k_gr <= 0)
    {
        return 0.0;
    }
    else
    {
        for (int i = 0; i < folding->folding.size(); ++i)
        {
            if (folding->folding[i]->lenght_of_loop == 3 &&
                (cur_length - heliset1->get(folding->folding[i]->input_helix)->D) >= 8)
            {
                return k_gr * 0.07;
            }
        }
        return k_gr;
    }
}

/// Учитывает время в текущем состоянии и переключает выбранную пару.
double structure::make_next_state_perehod(double suma)
{
    double LiveTime = 0.0;
    if (!folding->active_transitions.empty())
    {
        LiveTime = get_Livetime(suma);
        double time_start = time;
        double time_end = time + LiveTime;
        folding->livetime += LiveTime;

        if (time + LiveTime > Teta)
            time_end = Teta;

        foldings_list[index]->add_to_graph(time_start, LiveTime);
        time = time_end;

        const int chosen_idx = chooseNextState(folding->now_consts);
        auto &transition = folding->perehody[folding->active_transitions[chosen_idx]];
        const auto &not_now_pairs = get_not_now_pairs(cur_length, rib_start, rib_end);
        // Пока идёт моделирование, foldings_list потока только пополняется.
        // Ограничения меняют доступность перехода, но не его конечную маску.
        if (transition.destination < 0)
        {
            static thread_local std::vector<bool> tls_next_mask;
            tls_next_mask = folding->exists_pairs;
            tls_next_mask[transition.target_index] = transition.is_forming;
            transition.destination = get_or_create_state(tls_next_mask, not_now_pairs, heliset1, pairset1);
        }
        index = transition.destination;

        folding = foldings_list[index];
        folding->make_now_perehods_with_pairs(not_now_pairs);
    }
    else
    {
        LiveTime = 0.0001;
        double time_start = time;
        double time_end = time + LiveTime;
        folding->livetime += LiveTime;

        if (time + LiveTime > Teta)
            time_end = Teta;

        foldings_list[index]->add_to_graph(time_start, LiveTime);
        time = time_end;
    }
    return LiveTime;
}

/// Перемещает рибосому на кодон и обновляет затронутые пары.
double structure::make_ribosome_move(double suma)
{
    double LiveTime = get_Livetime(suma);
    double time_start = time;
    double time_end = time + LiveTime;
    folding->livetime += LiveTime;
    if (time + LiveTime > Teta)
        time_end = Teta;
    foldings_list[index]->add_to_graph(time_start, LiveTime);
    time = time_end;
    std::vector<int> next_pairs;
    int sum = 0;
    for (int i = 0; i < 3; ++i)
    {
        int pv = check_exist_pair(rib_end + 1 + i);
        next_pairs.push_back(pv);
        sum += pv;
    }

    if (sum == -3)
    {
        rib_end += 3;
        rib_start += 3;
        const auto &not_now_pairs = get_not_now_pairs(cur_length, rib_start, rib_end);
        folding->make_now_perehods_with_pairs(not_now_pairs);
    }
    else
    {
        std::vector<bool> new_exists = folding->exists_pairs;
        for (int i = 0; i < 3; ++i)
        {
            if (next_pairs[i] != -1)
                new_exists[next_pairs[i]] = false;
        }
        rib_end += 3;
        rib_start += 3;
        const auto &not_now_pairs = get_not_now_pairs(cur_length, rib_start, rib_end);
        index = get_or_create_state(new_exists, not_now_pairs, heliset1, pairset1);

        folding = foldings_list[index];
        foldings_list[index]->make_now_perehods_with_pairs(not_now_pairs);
    }
    return LiveTime;
}

/// Добавляет нуклеотид и пересчитывает доступные переходы.
double structure::make_rna_grow(double suma)
{
    cur_length += 1;
    double LiveTime = get_Livetime(suma);
    double time_start = time;
    double time_end = time + LiveTime;
    folding->livetime += LiveTime;
    if (time + LiveTime > Teta)
        time_end = Teta;
    foldings_list[index]->add_to_graph(time_start, LiveTime);
    time = time_end;
    if (cur_length >= ribo_footprint / 2 + 15 && ribosome_inishilesd == false && ribo_speed > 0)
    {
        ribosome_inishilesd = true;
        rib_start = -15;
        rib_end = 14;
    }
    const auto &not_now_pairs = get_not_now_pairs(cur_length, rib_start, rib_end);
    folding->make_now_perehods_with_pairs(not_now_pairs);
    return LiveTime;
}

/// Выполняет одну траекторию до Teta и добавляет её статистику к общей.
void structure::run_with_pairs(bool end_flag)
{
    for (int i = 0; i + 2 < static_cast<int>(main_sequence.length()); i += 3)
    {
        std::string codon = main_sequence.substr(i, 3);
        for (char &c : codon)
            c = std::toupper(c);
        precomputed_codon_speeds[i] = get_codon_speed(codon);
    }
    std::vector<int> grow_graph_local(graph_step, -500);
    std::vector<int> rib_graph_local(graph_step, -500);
    std::vector<int> dist_graph_local(graph_step, 0.0);
    std::vector<std::vector<double>> ribo_hists_local(3, std::vector<double>(main_sequence.length() + 1, 0.0));
    std::vector<std::vector<double>> poly_hists_local(3, std::vector<double>(main_sequence.length() + 1, 0.0));
    double LiveTime;
    GlobalCount = 0.0;
    ribosome_inishilesd = false;
    bool shpilka_passed = false;
    bool shpilka_dostignuta = false;
    double shpilka_time = -1.0;
    double shpilka_dostignuta_time = -1.0;
    std::vector<bool> exists_pairs;
    std::vector<int> not_now_pairs;
    rib_start = -1;
    rib_end = -1;
    int next_step_idx = 0;
    for (int i = 0; i < pairset1->pairset_size; ++i)
        exists_pairs.push_back(false);

    folding = std::make_shared<foldings>(exists_pairs, heliset1, pairset1);
    // Отрицательная скорость роста задаёт полностью синтезированную цепь.
    if (k_gr < 0)
    {
        cur_length = main_sequence.length();
        if (cur_length > ribo_footprint / 2 + 15 && ribo_speed > 0)
        {
            ribosome_inishilesd = true;
            rib_start = -15;
            rib_end = 14;
        }
    }
    while (time < Teta)
    {

        if (time == 0.0)
        {
            not_now_pairs = get_not_now_pairs(cur_length, rib_start, rib_end);
            int index_first = get_or_create_state(exists_pairs, not_now_pairs, heliset1, pairset1);
            folding = foldings_list[index_first];
            index = index_first;
        }
        // Отмечаем первое пересечение границ исследуемой шпильки.
        if (rib_end > 37 && ribosome_inishilesd && !shpilka_passed)
        {
            shpilka_time = time;
            shpilka_passed = true;
        }
        if (rib_end > 29 && ribosome_inishilesd && !shpilka_dostignuta)
        {
            shpilka_dostignuta_time = time;
            shpilka_dostignuta = true;
        }
        double now_ribo_speed = check_ribosom_step(rib_end, cur_length, ribosome_inishilesd);
        double now_grow_speed = check_grow_slow();
        if (cur_length == static_cast<int>(main_sequence.length()) && end_flag)
        {
            end_flag = false;
#pragma omp critical(io)
            print_lim_if_file(time);
        }
        // По знакам скоростей выбираем набор конкурирующих событий.
        if (k_gr > 0 && ribo_speed > 0)
        {
            if (cur_length < main_sequence.length())
            {

                static thread_local std::mt19937 gen(std::random_device{}());
                double total_rate = folding->total_rate + now_grow_speed + now_ribo_speed;
                std::uniform_real_distribution<> dis(0.0, total_rate);
                double r = dis(gen);
                if (r > folding->total_rate && r <= folding->total_rate + now_grow_speed)
                {

                    LiveTime = make_rna_grow(total_rate);
                }
                else
                {
                    if (r > folding->total_rate + now_grow_speed)
                    {
                        LiveTime = make_ribosome_move(total_rate);
                    }
                    else
                    {
                        LiveTime = make_next_state_perehod(total_rate);
                    }
                }
            }
            else
            {
                static thread_local std::mt19937 gen(std::random_device{}());
                double total_rate = folding->total_rate + now_ribo_speed;
                std::uniform_real_distribution<> dis(0.0, total_rate);
                double r = dis(gen);
                if (r > folding->total_rate)
                {
                    LiveTime = make_ribosome_move(total_rate);
                }
                else
                {
                    LiveTime = make_next_state_perehod(total_rate);
                }
            }
        }
        else
        {
            if (k_gr < 0 && ribo_speed > 0)
            {

                static thread_local std::mt19937 gen(std::random_device{}());
                double total_rate = folding->total_rate + now_ribo_speed;
                std::uniform_real_distribution<> dis(0.0, total_rate);
                double r = dis(gen);
                if (r > folding->total_rate)
                {
                    LiveTime = make_ribosome_move(total_rate);
                }
                else
                {
                    LiveTime = make_next_state_perehod(total_rate);
                }
            }
            else
            {
                if (k_gr > 0 && ribo_speed < 0)
                {
                    if (cur_length < main_sequence.length())
                    {
                        static thread_local std::mt19937 gen(std::random_device{}());
                        double total_rate = folding->total_rate + now_grow_speed;
                        std::uniform_real_distribution<> dis(0.0, total_rate);
                        double r = dis(gen);
                        if (r > folding->total_rate)
                        {
                            LiveTime = make_rna_grow(total_rate);
                        }
                        else
                        {
                            LiveTime = make_next_state_perehod(total_rate);
                        }
                    }
                    else
                    {
                        LiveTime = make_next_state_perehod(folding->total_rate);
                    }
                }
                else
                {
                    if (k_gr < 0 && ribo_speed < 0)
                    {
                        LiveTime = make_next_state_perehod(folding->total_rate);
                    }
                }
            }
        }

        GlobalCount++;
        double time_per_step = Teta / graph_step;
        // Один шаг может пересечь сразу несколько точек временной сетки.
        while (next_step_idx < graph_step && time >= time_per_step * next_step_idx)
        {
            grow_graph_local[next_step_idx] = cur_length;
            rib_graph_local[next_step_idx] = rib_end;
            if (ribosome_inishilesd && rib_end >= 0)
            {
                dist_graph_local[next_step_idx] = (int)(cur_length - rib_end);
            }
            else
            {
                dist_graph_local[next_step_idx] = (int)cur_length;
            }
            next_step_idx++;
        }
        int interval = static_cast<int>(time * 3.0 / Teta);
        if (interval > 2)
            interval = 2;

        if (ribosome_inishilesd && rib_end >= 0 && rib_end <= main_sequence.length())
        {
            ribo_hists_local[interval][rib_end] += LiveTime;
        }
        if (cur_length >= 0)
        {
            poly_hists_local[interval][cur_length] += LiveTime;
        }
    }

    // Добавляем локальные гистограммы в общую статистику один раз за траекторию.
#pragma omp critical(accum)
    {
        for (int i = 0; i < graph_step; ++i)
        {
            if (rib_graph_local[i] != -500)
            {
                rib_graph[i] += rib_graph_local[i];
            }
            else
            {
                rib_graph[i] += 0;
            }
        }
        for (int i = 0; i < graph_step; ++i)
        {
            if (grow_graph_local[i] != -500)
            {
                grow_graph[i] += grow_graph_local[i];
            }
            else
            {
                grow_graph[i] += 0;
            }
        }
        for (int i = 0; i < graph_step; ++i)
        {
            distance_graph[i] += dist_graph_local[i];
        }
        for (int k = 0; k < 3; ++k)
        {
            for (int i = 0; i <= main_sequence.length(); ++i)
            {
                ribo_hists_global[k][i] += ribo_hists_local[k][i];
            }
        }
        for (int k = 0; k < 3; ++k)
        {
            for (int i = 0; i <= main_sequence.length(); ++i)
            {
                poly_hists_global[k][i] += poly_hists_local[k][i];
            }
        }
        global_iter += GlobalCount;
        std::ofstream file1("rib_passed.txt", std::ios::app);

        if (shpilka_passed)
        {
            file1 << shpilka_time - shpilka_dostignuta_time << " ";
        }
        else
        {
            file1 << Teta << " ";
        }
        file1.close();
    } // конец critical(accum)
}
