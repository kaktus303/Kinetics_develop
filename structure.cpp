#include "structure.hpp"
#include "globals.hpp"
#include <iostream>
#include <fstream>
#include <array>
structure::structure(std::shared_ptr<heliset> in_heliset, int length,
                     const std::string &ID_val, std::shared_ptr<pairset> in_pairset)
    : ID(ID_val)
{
    // std::ofstream ribo_traj_file;
    RNA_length = length;
    heliset1 = in_heliset;
    pairset1 = in_pairset;
    heliset_size = in_heliset->heliset_size;
    exists.assign(heliset_size, false);

    graph_3.assign(100, std::vector<double>(length, 0.0));

    helix_rs2.resize(heliset_size);
    for (int i = 0; i < heliset_size; i++)
    {
        auto sh = in_heliset->get(i);
        helix_rs2[i] = sh->D;
    }
    precomputed_codon_speeds.resize(main_sequence.length(), 1.0);

    // if (ribo_speed > 0.0)
    // // {
    // //     ribo_trajectory.open("ribosome_trajectory.txt", std::ios::out | std::ios::trunc);
    // //     if (ribo_trajectory.is_open())
    // //     {
    // //         //ribo_trajectory << "# Time(s)\tPosition_nt\tPosition_codon\tFolding_energy\n";
    // //         //std::cout << "[INFO] Ribosome trajectory file opened: ribosome_trajectory.txt\n";
    // //     }
    // //     else
    // //     {
    // //         //std::cerr << "[WARNING] Cannot open ribosome_trajectory.txt\n";
    // //     }
    // // }
}
int structure::chooseNextState(const std::vector<double> &probabilities)
{
    if (probabilities.empty())
    {
        std::cerr << "Error: empty probability vector\n";
        return -1;
    }
    // Генератор случайных чисел (thread_local — иначе гонка при OpenMP)
    static thread_local std::mt19937 gen(std::random_device{}());

    // Генерируем случайное число от 0 до sum
    std::uniform_real_distribution<> dis(0.0, 1.0);
    double r = dis(gen);

    // Выбираем состояние
    double cumulative = 0.0;
    for (size_t i = 0; i < probabilities.size(); ++i)
    {
        cumulative += probabilities[i];
        if (r <= cumulative)
        {
            return i;
        }
    }

    // На случай округлений возвращаем последнее состояние
    return probabilities.size() - 1;
}

// Получаем время жизни структуры
double structure::get_Livetime(double lambda)
{
    static thread_local std::mt19937 gen(std::random_device{}());

    std::exponential_distribution<double> dist(lambda);
    return dist(gen);
}
void make_logging(std::shared_ptr<foldings> folding, double time, double now_time)
{
    std::ofstream file("trajectory.txt", std::ios::app);

    file << "Now time = " << "  " << now_time << "   " << "time = " << time << "   " << folding->bracket_dots(main_sequence.length()) << "\n";

    file.close();
}
void print_lim_if_file(double end_time)
{
    std::ofstream file("run_info.txt", std::ios::app); // открываем в режиме добавления

    file << "\nsequence formation end = " << end_time;

    file.close(); // закрываем файл
}

// ==========================================================================
// ===                                                                    ===
// ===                      МЕЛКОЗЕРНИСТЫЙ МЕТОД                           ===
// ===                                                                    ===
// ==========================================================================

// Доделать инциализациюю РНК

// bool structure::check_ribosom_step(int rib_end, int cur_length, bool rib_init)
// {
//     // std::cout << "Проверка 1 : Rib_end = " << rib_end << " init = " << rib_init << "\n";

//     bool flag;
//     if ((rib_end + 1 < cur_length - 1) && rib_init)
//     {
//         // std::cout << "Проверка2";
//         for (int i = 0; i < pairset1->chained_pairs[rib_end + 1].size(); ++i)
//         {
//             if (folding->exists_pairs[pairset1->chained_pairs[rib_end + 1][i]] == 1)
//             {
//                 // std::cout << "Заблокированно\n";
//                 return false;
//             }
//         }
//         return true;
//     }
//     else
//         return false;
// }
double get_codon_speed(std::string codon)
{
    if (codon_multipliers.count(codon))
    {
        return codon_multipliers[codon];
    }
    return 1.0;
}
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
                // std::cout << "Заблокированно\n";
                // std::cout << "\nCodon = " << get_codon_speed(codon) << "\n";
                return pairset1->chained_pairs[l][i];
            }
        }
    return -1;
}
double structure::check_ribosom_step(int rib_end, int cur_length, bool rib_init)
{
    // std::cout << "Проверка 1 : Rib_end = " << rib_end << " init = " << rib_init << "\n";

    bool flag;
    double k1;
    if ((rib_end + 1 <= cur_length - 1) && rib_init)
    {
        // std::cout << "Проверка2";
        // Фиксированный массив вместо vector — функция вызывается на каждом
        // шаге Гиллеспи, heap-аллокация здесь недопустима.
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
            // Переиспользуемый буфер маски (функция нерекурсивна — безопасно)
            static thread_local std::vector<bool> tls_new_exists;
            tls_new_exists = folding->exists_pairs;
            for (int i = 0; i < 3; ++i)
            {
                if (next_pairs[i] != -1)
                    tls_new_exists[next_pairs[i]] = false;
            }
            const auto &not_now_pairs = get_not_now_pairs(cur_length, rib_start, rib_end);
            int now_index = get_or_create_state(tls_new_exists, not_now_pairs, heliset1, pairset1);
            // foldings temp_state(new_exists, heliset1, pairset1);
            k1 = k0 * exp((folding->folding_energy - foldings_list[now_index]->folding_energy - 2700) / RT);
        }
        // Кодонная скорость: берём из предвычисленного массива
        // (заполняется на всю последовательность в run_with_pairs),
        // fallback на старый путь только при невыровненной позиции
        int codon_pos = rib_end - 14;
        double codon_mult;
        if (codon_pos >= 0 && codon_pos % 3 == 0 &&
            codon_pos < static_cast<int>(precomputed_codon_speeds.size()))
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
        // for (int i = 0; i < pairset1->chained_pairs[rib_end + 1].size(); ++i)
        // {
        //     if (folding->exists_pairs[pairset1->chained_pairs[rib_end + 1][i]] == 1)
        //     {
        //         // std::cout << "Заблокированно\n";
        //         // std::cout << "\nCodon = " << get_codon_speed(codon) << "\n";
        //         return ribo_speed;
        //     }
        // }
        // std::cout << "\nK1 = " << k1 << "\n";
        // std::cout << "\nK1 = " << k1 << "\nK2 = " << k2 << "\nK = " << k1 * k2 / (k1 + k2) << "\n";
        if (k1 == 1)
            return k2;

        return k1 * k2 / (k1 + k2);
    }
    else
        return 0.0;
    // return ribo_speed;
}
const std::vector<int> &structure::get_not_now_pairs(int cur_length, int rib_start, int rib_end)
{
    // Результат зависит только от этой тройки параметров (pairset фиксирован),
    // поэтому кэшируем: на большинстве шагов Гиллеспи окружение не меняется.
    // Возвращаем const-ссылку на кэш — нулевые аллокации на горячем пути.
    if (cur_length == nnp_cache_cl && rib_start == nnp_cache_rs && rib_end == nnp_cache_re)
        return nnp_cache_result;

    std::vector<int> result;
    for (int i = 0; i < pairset1->pairset_size; ++i)
    {
        auto p = pairset1->get(i);

        // 1. Заблокировано транскрипцией (ещё не синтезировано)
        bool blocked_by_transcription = !p->check_pair(cur_length);

        // 2. Заблокировано рибосомой
        bool blocked_by_ribosome = false;
        if (rib_end >= 0)
        {
            if ((p->A >= rib_start && p->A <= rib_end) ||
                (p->B >= rib_start && p->B <= rib_end))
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
            if (folding->folding[i]->lenght_of_loop == 3 && (cur_length - heliset1->get(folding->folding[i]->input_helix)->D) >= 8)
            {
                // std::cout << "Газ страпониться\n";
                return k_gr * 0.07;
            }
        }
        return k_gr;
    }
}
// renew_foldings_list_with_pairs УДАЛЁН: раньше на каждый шаг роста цепи
// и транслокации пересчитывались now_perehody у ВСЕХ когда-либо созданных
// состояний — O(F * P). Это избыточно: состояние пересчитывается при входе
// в него (get_or_create_state / явный вызов после переключения folding).
// Достаточно точечно обновлять ТЕКУЩЕЕ состояние, если оно не менялось.
double structure::make_next_state_perehod(double suma)
{
    double LiveTime = 0.0;
    if (folding->now_perehody.size() != 0)
    {
        LiveTime = get_Livetime(suma);
        double time_start = time;
        double time_end = time + LiveTime;
        folding->livetime += LiveTime;

        if (time + LiveTime > Teta)
            time_end = Teta;

        foldings_list[index]->add_to_graph(time_start, LiveTime);
        time = time_end;

        int chosen_idx = chooseNextState(folding->now_consts);
        auto chosen_p = folding->now_perehody[chosen_idx];

        // 2. Формируем маску для БУДУЩЕГО состояния.
        // Переиспользуемый буфер: на каждом шаге раньше выделялась куча.
        // Буфер нерекурсивен (make_next_state_perehod не вызывается из
        // get_or_create_state), поэтому thread_local здесь безопасен.
        static thread_local std::vector<bool> tls_next_mask;
        tls_next_mask = folding->exists_pairs;
        tls_next_mask[chosen_p.target_index] = chosen_p.is_forming;

        // 3. Получаем список заблокированных пар для текущего момента
        const auto &not_now_pairs = get_not_now_pairs(cur_length, rib_start, rib_end);
        // std::cout << "\nNOT NOW PAIRS SIZE = " << not_now_pairs.size() << "\n";

        // 4. Пытаемся найти или создать состояние (передаем маску!)
        index = get_or_create_state(tls_next_mask, not_now_pairs, heliset1, pairset1);

        // 5. Просто переключаем указатель на объект из глобального списка
        folding = foldings_list[index];
        foldings_list[index]->make_now_perehods_with_pairs(not_now_pairs);

        // foldings_list[index]->add_to_graph(time_start, LiveTime);
    }
    else
    {
        // Тупиковое состояние (некуда идти)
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
double structure::make_ribosome_move(double now_ribo_speed, double suma)
{
    // rib_end += 3;
    // rib_start + 3;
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

    if (sum == -3) // rib_end += 3;
    // rib_start += 3;
    {
        rib_end += 3;
        rib_start += 3;
        const auto &not_now_pairs = get_not_now_pairs(cur_length, rib_start, rib_end);
        // Состояние не меняется — обновляем доступные переходы только у текущего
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
        // foldings temp_state(new_exists, heliset1, pairset1);
        rib_end += 3;
        rib_start += 3;
        const auto &not_now_pairs = get_not_now_pairs(cur_length, rib_start, rib_end);
        index = get_or_create_state(new_exists, not_now_pairs, heliset1, pairset1);

        // 5. Просто переключаем указатель на объект из глобального списка
        folding = foldings_list[index];
        foldings_list[index]->make_now_perehods_with_pairs(not_now_pairs);
    }

    // std::vector<int> next_pairs;
    // int sum;
    // for (int i = 0; i < 3; ++i)
    // {
    //     next_pairs.push_back(check_exist_pair(rib_end + 1 + i));
    //     sum += check_exist_pair(rib_end + 1 + i);
    // }

    // if (sum == -3)
    // {
    //     rib_end += 3;
    //     rib_start += 3;
    //     std::vector<int> not_now_pairs = get_not_now_pairs(cur_length, rib_start, rib_end);
    //     renew_foldings_list_with_pairs(not_now_pairs);
    // }
    // else
    // {
    //     std::vector<bool> new_exists = folding->exists_pairs;
    //     for (int i = 0; i < 3; ++i)
    //     {
    //         if (next_pairs[i] != -1)
    //             new_exists[next_pairs[i]] = false;
    //     }
    //     foldings temp_state(new_exists, heliset1, pairset1);
    //     double k = exp(-(folding->folding_energy - temp_state.folding_energy + 2.7) / RT);
    //     static std::mt19937 gen(std::random_device{}());
    //     std::uniform_real_distribution<> dis(0.0, 1.0);
    //     double r = dis(gen);

    //     if (r < k)
    //     {
    //         // ТЩЕТНАЯ ТРАНСЛОКАЦИЯ (Futile step)
    //         // Шаг не удался. Время потрачено, но позиция не меняется.
    //         rib_end += 3;
    //         // std::cout << "good job"
    //         rib_start += 3;
    //         std::vector<int> not_now_pairs = get_not_now_pairs(cur_length, rib_start, rib_end);
    //         // std::cout << "\nNOT NOW PAIRS SIZE = " << not_now_pairs.size() << "\n";

    //         // 4. Пытаемся найти или создать состояние (передаем маску!)
    //         index = get_or_create_state(new_exists, not_now_pairs, heliset1, pairset1);

    //         // 5. Просто переключаем указатель на объект из глобального списка
    //         folding = foldings_list[index];
    //         foldings_list[index]->make_now_perehods_with_pairs(not_now_pairs);
    //         return LiveTime;
    //     }
    // }
    // rib_end += 3;
    // rib_start += 3;
    return LiveTime;
}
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
    // Состояние не меняется — обновляем доступные переходы только у текущего
    folding->make_now_perehods_with_pairs(not_now_pairs);
    return LiveTime;
}
void structure::run_with_pairs(bool logging, bool now_logging, bool end_flag)
{
    // Предвычисляем кодонные скорости на ВСЮ последовательность сразу:
    // при растущей цепи cur_length на старте мал, и старый цикл
    // "до cur_length - 3" оставлял позиции незаполненными (= 1.0)
    for (int i = 0; i + 2 < static_cast<int>(main_sequence.length()); i += 3)
    {
        std::string codon = main_sequence.substr(i, 3);
        for (char &c : codon)
            c = std::toupper(c);
        precomputed_codon_speeds[i] = get_codon_speed(codon);
    }
    // std::vector<int> rib_graph(graph_step, -500);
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
    int cur_length_old = -1;
    bool now_flag = end_flag;
    std::vector<int> not_now_pairs;
    rib_start = -1;
    rib_end = -1;
    int next_step_idx = 0;
    // начала ли рибосома движение
    for (int i = 0; i < pairset1->pairset_size; ++i)
        exists_pairs.push_back(false);

    folding = std::make_shared<foldings>(exists_pairs, heliset1, pairset1);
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
    // int index_first = get_or_create_state(exists_pairs, not_now_pairs, heliset1, pairset1);
    // folding = foldings_list[index_first];
    while (time < Teta)
    {

        // std::cout << ribosome_inishilesd;
        //  if (ribo_speed > 0.0)
        //  {
        //      rib_start = static_cast<int>(ribo_speed * time) - 15;
        //      if (rib_start >= static_cast<int>(main_sequence.length()))
        //          rib_start = -1; // рибосома уже вышла
        //      rib_end = std::min(static_cast<int>(main_sequence.length()) - 1,
        //                         rib_start + ribo_footprint - 1);
        //  }

        // not_now_pairs = get_not_now_pairs(cur_length, rib_start, rib_end);
        if (time == 0.0)
        {
            not_now_pairs = get_not_now_pairs(cur_length, rib_start, rib_end);
            int index_first = get_or_create_state(exists_pairs, not_now_pairs, heliset1, pairset1);
            folding = foldings_list[index_first];
            index = index_first;
        }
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
        // index = get_or_create_state(exists_pairs, not_now_pairs, heliset1, pairset1);
        // folding = foldings_list[index];
        // folding->make_now_perehods_with_pairs(not_now_pairs);
        double now_ribo_speed = check_ribosom_step(rib_end, cur_length, ribosome_inishilesd);
        double now_grow_speed = check_grow_slow();
        if (cur_length == static_cast<int>(main_sequence.length()) && end_flag)
        {
            end_flag = false;
#pragma omp critical(io)
            print_lim_if_file(time);
        }
        // Растет и РНК и движется рибосома
        if (k_gr > 0 && ribo_speed > 0)
        {
            // Идет рост РНК
            if (cur_length < main_sequence.length())
            {

                static thread_local std::mt19937 gen(std::random_device{}());
                double total_rate = folding->total_rate + now_grow_speed + now_ribo_speed;
                // std::cout << "\ntotal = " << folding->total_rate << "\n";
                //   Генерируем случайное число от 0 до sum
                std::uniform_real_distribution<> dis(0.0, total_rate);
                // Рибосома может двигаться
                double r = dis(gen);
                // Выпал рост цепи
                if (r > folding->total_rate && r <= folding->total_rate + now_grow_speed)
                {

                    LiveTime = make_rna_grow(total_rate);
                }
                else
                {
                    // Выпало движение риюосомы
                    if (r > folding->total_rate + now_grow_speed)
                    {
                        LiveTime = make_ribosome_move(now_ribo_speed, total_rate);
                    }
                    else
                    {
                        // Выпал переход между состояниями
                        LiveTime = make_next_state_perehod(total_rate);
                    }
                }
            }
            else
            {
                // Цепь закончила свой рост
                static thread_local std::mt19937 gen(std::random_device{}());
                double total_rate = folding->total_rate + now_ribo_speed;
                // Генерируем случайное число от 0 до sum
                std::uniform_real_distribution<> dis(0.0, total_rate);
                // double now_ribo_speed = check_ribosom_step(rib_end, cur_length, ribosome_inishilesd);
                double r = dis(gen);
                if (r > folding->total_rate)
                {
                    // Движение РНК
                    LiveTime = make_ribosome_move(now_ribo_speed, total_rate);
                }
                else
                {
                    LiveTime = make_next_state_perehod(total_rate);
                }
            }
        }
        else
        {
            // Нет роста цепи только, только рост РНК
            if (k_gr < 0 && ribo_speed > 0)
            {

                static thread_local std::mt19937 gen(std::random_device{}());
                double total_rate = folding->total_rate + now_ribo_speed;
                // std::cout << "||| " << total_rate << "|||\n";
                //  Генерируем случайное число от 0 до sum
                std::uniform_real_distribution<> dis(0.0, total_rate);
                double r = dis(gen);
                if (r > folding->total_rate)
                {
                    // Движение РНК
                    LiveTime = make_ribosome_move(now_ribo_speed, total_rate);
                }
                else
                {
                    // Переход между состояниями
                    LiveTime = make_next_state_perehod(total_rate);
                }
            }
            else
            {
                // Только рост цепи, РНК не движется
                if (k_gr > 0 && ribo_speed < 0)
                {
                    if (cur_length < main_sequence.length())
                    {
                        // Цепь растет, РНК не движется
                        static thread_local std::mt19937 gen(std::random_device{}());
                        double total_rate = folding->total_rate + now_grow_speed;
                        // Генерируем случайное число от 0 до sum
                        std::uniform_real_distribution<> dis(0.0, total_rate);
                        double r = dis(gen);
                        if (r > folding->total_rate)
                        {
                            // Выпало движение цепи
                            LiveTime = make_rna_grow(total_rate);
                        }
                        else
                        {
                            // Выпало смена состояния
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
                    // Только движение рибосомы, рост не
                    if (k_gr < 0 && ribo_speed < 0)
                    {
                        // Ничего нет просто роса
                        LiveTime = make_next_state_perehod(folding->total_rate);
                    }
                }
            }
        }
        // index = get_index_with_pairs(folding, not_now_pairs);
        // folding = foldings_list[index];
        // folding->make_now_perehods_with_pairs(not_now_pairs);
        // if (folding->now_perehody.size() == 0)
        //     LiveTime = 0.001;
        // else
        //     LiveTime = get_Livetime(folding->total_rate);
        // std::cout << "Folding total rate - " << folding->total_rate << " ";
        // double time_start = time;
        // double time_end = time + LiveTime;
        // folding->livetime += LiveTime;

        // if (time + LiveTime > Teta)
        //     time_end = Teta;
        // foldings_list[index]->add_to_graph(time_start, LiveTime);
        // time = time_end;

        // if (folding->now_perehody.size() != 0)
        //     folding = std::make_shared<foldings>(*(folding->now_perehody[chooseNextState(folding->now_consts)]->structure));
        GlobalCount++;
        cur_length_old = cur_length;
        // Внутри run_with_pairs перед while

        // Внутри while в самом конце
        double time_per_step = Teta / graph_step;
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

        //  Если рибосома на цепи, добавляем время нахождения в текущем нуклеотиде
        if (ribosome_inishilesd && rib_end >= 0 && rib_end <= main_sequence.length())
        {
            ribo_hists_local[interval][rib_end] += LiveTime;
        }
        if (cur_length >= 0)
        {
            poly_hists_local[interval][cur_length] += LiveTime;
        }

        // std::cout << "This is the end Time = " << time << " Gloabalcount = " << GlobalCount << " Folding = " << folding->bracket_dots(main_sequence.length()) << " Folding energy = " << folding->folding_energy << " " << " Cur_leanght = " << cur_length << " Rib_end = " << rib_end << "\n";
    }
    // if (now_flag)
    // {
    //     std::ofstream file("run_info.txt", std::ios::app);

    //     file << "\nRib - ";
    //     for (int i = 0; i < graph_step; ++i)
    //     {
    //         if (rib_graph[i] == -500)
    //             file << 0 << " ";
    //         else
    //             file << rib_graph[i] << " ";
    //     }
    //     file.close(); // закрываем файл
    // }
    // === Слияние локальных аккумуляторов в общие графы ===
    // Короткая критическая секция один раз за прогон (дешёвая):
    // глобальные графы разделяются между потоками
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
    std::ofstream file("run_info.txt", std::ios::app);
    global_iter += GlobalCount;
    // file << "\nGrow - ";
    // for (int i = 0; i < graph_step; ++i)
    // {
    //     file << grow_graph[i] << " ";
    // }
    file.close(); // закрываем файл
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
    // std::cout << GlobalCount << "\n";
}