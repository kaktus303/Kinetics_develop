#include "folding.hpp"
#include <cmath>
#include <sstream>
#include <algorithm>
#include "globals.hpp"
#include <chrono>
//================= LOOP ==================

loop::loop(int in, const std::vector<int> &out, std::shared_ptr<heliset> input_heliset)
    : input_helix(in), output_helix(out), heliset1(input_heliset)
{
    energy_calculation();
}
std::vector<loop> foldings::detect_all_loops(std::shared_ptr<pairset> ps)
{
    int n = main_sequence.length();

    // 1. Создаем карту n2p (nucleotide to pair index)
    // Это критически важно для производительности O(N)
    std::vector<int> n2p(n, -1);
    std::vector<int> active_indices;

    for (int i = 0; i < exists_pairs.size(); ++i)
    {
        if (exists_pairs[i])
        {
            n2p[ps->pairs[i]->A] = i;
            n2p[ps->pairs[i]->B] = i;
            active_indices.push_back(i);
        }
    }

    std::vector<loop> detected_loops;

    // 2. Находим внешнюю петлю (External Loop)
    // Она закрывается "виртуальной" парой с индексом -1
    detected_loops.emplace_back(-1, n2p, ps);

    // 3. Для каждой активной пары создаем объект Loop.
    // Конструктор Loop сам просканирует пространство внутри пары.
    for (int p_idx : active_indices)
    {
        detected_loops.emplace_back(p_idx, n2p, ps);
    }

    return detected_loops;
}
loop::loop(int c_idx,
           const std::vector<int> &n2p,
           const std::shared_ptr<pairset> &ps,
           LoopType t)
    : closing_pair_idx(c_idx), type(t)
{
    // Если это не внешняя петля (EXTERNAL), берем границы закрывающей пары
    int L, R;
    if (c_idx != -1)
    {
        L = ps->pairs[c_idx]->A;
        R = ps->pairs[c_idx]->B;
    }
    else
    {
        // Для EXTERNAL петли границы — это вся последовательность
        L = -1;
        R = n2p.size();
    }

    // Сканируем пространство между L и R
    for (int k = L + 1; k < R; ++k)
    {
        int found_pair_idx = n2p[k];

        if (found_pair_idx == -1)
        {
            // Нуклеотид не спарен — добавляем в список неспаренных
            unpaired_nodes.push_back(k);
        }
        else
        {
            // Нашли пару! Она является внутренней ветвью для этой петли
            inner_pairs_indices.push_back(found_pair_idx);

            // ОЧЕНЬ ВАЖНО: прыгаем сразу за правую сторону этой найденной пары,
            // чтобы не сканировать её внутренности (они принадлежат другой петле)
            k = ps->pairs[found_pair_idx]->B;
        }
    }

    // Автоматически определяем тип петли по количеству найденных ветвей
    if (c_idx == -1)
    {
        type = EXTERNAL;
    }
    else
    {
        size_t branches = inner_pairs_indices.size();
        if (branches == 0)
            type = HAIRPIN;
        else if (branches == 1)
            type = INTERNAL; // Сюда входят и Bulge
        else
            type = MULTI;
    }
}
void loop::sort()
{
    std::sort(output_helix.begin(), output_helix.end());
}

//================= FOLDINGS ==================

foldings::foldings(const std::vector<bool> exists1, std::shared_ptr<heliset> in_heliset)
    : heliset1(in_heliset),
      time_graph(graph_step, 0.0)
{
    heliset_size = heliset1->helices.size();
    perehody.resize(heliset_size);
    outside_const.resize(heliset_size);
    exists = exists1;
    down_loop.resize(heliset_size);
    up_loop.resize(heliset_size);
    loops_add();

    livetime = 0.0;
}

foldings::foldings(const foldings &f)
    : heliset1(f.heliset1),
      heliset_size(f.heliset_size),
      folding(f.folding),
      exists(f.exists),
      folding_energy(f.folding_energy),
      loops_energy(f.loops_energy),
      livetime(f.livetime),
      time_graph(f.time_graph),
      perehody(f.perehody),
      total_rate(f.total_rate),
      now_consts(f.now_consts),
      now_perehody(f.now_perehody),
      exists_pairs(f.exists_pairs),
      pairset1(f.pairset1),
      number_of_pairs(f.number_of_pairs)
{
}

//-----------------------
foldings::foldings(std::vector<bool> exists1, std::shared_ptr<heliset> in_heliset, std::shared_ptr<pairset> in_pairset)
    : heliset1(in_heliset),
      time_graph(graph_step, 0.0),
      pairset1(in_pairset)
{
    auto start = std::chrono::high_resolution_clock::now();

    heliset_size = heliset1->heliset_size;
    perehody.resize(heliset_size);
    outside_const.resize(heliset_size);
    exists_pairs = exists1;
    // exists уже должен быть заполнен в get_index_with_pairs через кэш
    // поэтому здесь просто пропускаем, если exists уже есть
    if (exists.empty())
        exists = reconstruct_helices_from_bool(pairset1);
    down_loop.resize(heliset_size);
    up_loop.resize(heliset_size);
    loops_add();

    for (int i = 0; i < exists_pairs.size(); ++i)
        number_of_pairs += exists_pairs[i];

    livetime = 0.0;

    auto end = std::chrono::high_resolution_clock::now();
    double ms = std::chrono::duration<double, std::milli>(end - start).count();

    static int constructor_count = 0;
    if (++constructor_count % 50 == 0 || ms > 2.0)
    {
        // std::cout << "[TIME] foldings constructor took " << ms
        //           << " ms (call #" << constructor_count << ")\n";
    }
}
void foldings::loops_add()
{
    // 1️⃣ Очищаем список петель
    folding.clear();

    // Вектор-ключ для поиска в loops_list
    std::vector<int> key;

    // 2️⃣ Инициализируем up_loop и down_loop
    for (int i = 0; i < heliset_size; ++i)
    {
        down_loop[i] = -1;
        up_loop[i] = -1;
    }

    // 3️⃣ Проходим по всем спиралям heliset
    for (int k = 0; k < heliset_size; ++k)
    {
        if (exists[k])
        {
            // Получаем список "верхних" спиралей
            std::vector<int> upper = upper_helix(k);

            // Формируем ключ (копия upper + текущий индекс k)
            key = upper;
            key.push_back(k);

            std::shared_ptr<loop> loop_ptr;

            // Проверяем, есть ли уже такая петля в rna1.loops_list
            auto it = loops_list.find(key);
            if (it != loops_list.end())
            {
                // Если есть — используем существующую
                loop_ptr = it->second;
                folding.push_back(loop_ptr);
            }
            else
            {
                // Если нет — создаём новую петлю
                loop_ptr = std::make_shared<loop>(k, upper, heliset1);
                // loop_ptr->output_helix.clear(); // аналог output_helix = null;
                loops_list[key] = loop_ptr;
                folding.push_back(loop_ptr);
            }

            // 4️⃣ Обновляем связи up_loop и down_loop
            int loop_index = static_cast<int>(folding.size() - 1);

            up_loop[k] = loop_index;

            for (int i = 0; i < static_cast<int>(upper.size()); ++i)
            {
                int k1 = upper[i];
                down_loop[k1] = loop_index;
            }
        }
    }

    // 5️⃣ После добавления всех петель — пересчитываем энергию структуры
    energy_calculation();
}

void foldings::delete_helix(int t)
{
    if (t >= 0 && t < (int)exists.size())
        exists[t] = false;
}

void foldings::add_helix(int t)
{
    if (t >= 0 && t < (int)exists.size())
        exists[t] = true;
    energy_calculation();
}

double foldings::if_add_helix(int t)
{
    add_helix(t);
    energy_calculation();
    double e = loops_energy;
    delete_helix(t);
    return e;
}

std::string foldings::bracket_dots(int sequence_length)
{
    // 1️⃣ Массив символов для выходной строки
    std::vector<char> output_folding(sequence_length, '.'); // все точки

    // 2️⃣ Векторы для хранения информации
    std::vector<int> slid_index;                           // индексы скользящих петель
    std::vector<int> exists_helises = index_exists_true(); // индексы существующих спиралей

    // 3️⃣ Основной цикл по спиралям
    for (int i = 0; i < static_cast<int>(exists_helises.size()); ++i)
    {
        bool correct_helix = true; // спираль без скольжения
        int I = exists_helises[i];

        for (int j = 0; j < static_cast<int>(exists_helises.size()); ++j)
        {
            int J = exists_helises[j];
            if (heliset1->Compatible[I][J] > 0)
            {
                slid_index.push_back(heliset1->Compatible[I][J]);
                correct_helix = false;
            }
        }

        // Если обычная спираль — расставляем скобки
        if (correct_helix)
        {
            std::shared_ptr<helix> helix1 = heliset1->get(I);
            for (int j = helix1->A; j <= helix1->B && j < sequence_length; ++j)
                output_folding[j] = '(';
            for (int j = helix1->C; j <= helix1->D && j < sequence_length; ++j)
                output_folding[j] = ')';
        }
    }

    // 4️⃣ Если есть скользящие петли (slid_helix)
    std::ostringstream slid_helises_stream;

    // if (!slid_index.empty())
    // {
    //     // убираем дубликаты индексов
    //     std::sort(slid_index.begin(), slid_index.end());
    //     slid_index.erase(std::unique(slid_index.begin(), slid_index.end()), slid_index.end());

    //     for (int idx : slid_index)
    //     {
    //          std::shared_ptr<slid_helix> helix1 = heliset1->slid_heliset_array[idx];
    //         if (!helix1)
    //             continue;

    //         slid_helises_stream << helix1->toString(); // добавляем строковое описание

    //         // Левая и правая пары плеч
    //         for (int j = helix1->A1; j <= helix1->B1 && j < sequence_length; ++j)
    //             output_folding[j] = '(';
    //         for (int j = helix1->C1; j <= helix1->D1 && j < sequence_length; ++j)
    //             output_folding[j] = ')';
    //         for (int j = helix1->A2; j <= helix1->B2 && j < sequence_length; ++j)
    //             output_folding[j] = '(';
    //         for (int j = helix1->C2; j <= helix1->D2 && j < sequence_length; ++j)
    //             output_folding[j] = ')';
    //     }
    // }

    // 5️⃣ Формируем финальную строку
    std::string result(output_folding.begin(), output_folding.end());

    if (!slid_index.empty())
    {
        result += "\t" + slid_helises_stream.str();
    }
    // ====================== ВИЗУАЛИЗАЦИЯ РИБОСОМЫ ======================

    return result;
}

std::vector<int> foldings::index_exists_true()
{
    std::vector<int> idx;
    for (int i = 0; i < (int)exists.size(); ++i)
        if (exists[i])
            idx.push_back(i);
    return idx;
}
std::vector<int> foldings::upper_helix(int k)
{
    std::vector<int> upper; // список спиралей, находящихся выше рассматриваемой

    // получаем текущую спираль
    std::shared_ptr<helix> sh_k = heliset1->get(k);
    int l = sh_k->A;
    int r = sh_k->D;

    // проходим по всем возможным спиралям сверху вниз
    for (int i = heliset_size - 1; i >= 0; --i)
    {
        std::shared_ptr<helix> sh_i = heliset1->get(i);

        // если спирали совместимы и вторая спираль существует
        if (heliset1->Compatible[k][i] >= 0 && exists[i])
        {
            // проверяем, находится ли спираль i внутри спирали k
            if ((sh_i->A > l) && (sh_i->D < r))
            {
                upper.push_back(i);
                r = sh_i->D; // обновляем правую границу
            }
        }
    }

    return upper;
}
void foldings::print_folding(foldings f, std::string seq)
{
    std::cout << f.bracket_dots(seq.length()) << "\n"
              << f.folding_energy << "\n";
}

void foldings::add_to_graph(double CurrTime, double LiveTime)
{
    if (LiveTime <= 0.0 || graph_step <= 0 || Teta <= 0.0)
        return;

    double EndTime = CurrTime + LiveTime;
    if (CurrTime >= Teta)
        return;
    if (EndTime > Teta)
        EndTime = Teta; // ограничиваем общим временем

    double dt = Teta / graph_step; // длина одного бина

    // Находим начальный и конечный бины
    int bin_start = static_cast<int>(CurrTime / dt);
    int bin_end = static_cast<int>(EndTime / dt);

    if (bin_start == bin_end)
    {
        // Состояние целиком внутри одного бина
        if (bin_start < graph_step)
        {
            time_graph[bin_start] += (EndTime - CurrTime);
            // if (exists_pairs[2] == 1 && exists_pairs[4] == 1 && exists_pairs[6] == 1)
            // {
            //     history[now_run][bin_start] += (EndTime - CurrTime);
            // }
        }
    }
    else
    {
        // Состояние пересекает границы бинов
        // 1. Добавляем кусочек в первый бин
        if (bin_start < graph_step)
        {
            time_graph[bin_start] += (dt * (bin_start + 1) - CurrTime);
            // if (exists_pairs[2] == 1 && exists_pairs[4] == 1 && exists_pairs[6] == 1)
            // {
            //     history[now_run][bin_start] += (dt * (bin_start + 1) - CurrTime);
            // }
        }
        // 2. Заполняем промежуточные бины целиком
        for (int i = bin_start + 1; i < bin_end && i < graph_step; ++i)
        {
            time_graph[i] += dt;
            // if (exists_pairs[2] == 1 && exists_pairs[4] == 1 && exists_pairs[6] == 1)
            // {
            //     history[now_run][i] += dt;
            // }
        }

        // 3. Добавляем остаток в последний бин
        if (bin_end < graph_step)
        {
            time_graph[bin_end] += (EndTime - dt * bin_end);
            // if (exists_pairs[2] == 1 && exists_pairs[4] == 1 && exists_pairs[6] == 1)
            // {
            //     history[now_run][bin_end] += (EndTime - dt * bin_end);
            
            // }
        }
    }
}
void foldings::normalize_graph()
{
    if (time_graph.empty())
        return;

    const size_t original_expected = static_cast<size_t>(graph_step);

    // 1. Если размер уже graph_step + 1 — значит уже нормализован, просто выходим
    if (time_graph.size() == original_expected + 1)
    {
        return;
    }

    // 2. Если размер graph_step — нормализуем и добавляем 0
    if (time_graph.size() == original_expected)
    {
        double dt = Teta / graph_step;
        double norm_factor = static_cast<double>(M) * dt;

        for (double &v : time_graph)
        {
            v /= norm_factor;
        }

        time_graph.insert(time_graph.begin(), 0.0);
        return;
    }

    // 3. Неизвестный размер — выводим предупреждение и пытаемся исправить
    std::cerr << "WARNING: normalize_graph() - unexpected time_graph size = "
              << time_graph.size() << " (expected " << original_expected
              << " or " << original_expected + 1 << ")\n";

    // Пытаемся нормализовать то, что есть
    double dt = Teta / graph_step;
    double norm_factor = static_cast<double>(M) * dt;

    for (double &v : time_graph)
    {
        v /= norm_factor;
    }

    // Добавляем 0, если его нет в начале
    if (time_graph[0] != 0.0)
    {
        time_graph.insert(time_graph.begin(), 0.0);
    }
}
bool foldings::can_be_now(std::vector<int> not_now_helices)
{
    for (int i = 0; i < not_now_helices.size(); ++i)
    {
        if (exists[not_now_helices[i]] == 1)
            return false;
    }
    return true;
}
void foldings::get_pairs()
{
    for (int i = 0; i < exists.size(); ++i)
    {
        if (exists[i])
        {
            for (int j = 0; j < heliset1->get(i)->pairs.size(); ++j)
            {
                pairs.push_back(heliset1->get(i)->pairs[j]);
            }
        }
    }
}
std::vector<bool> foldings::reconstruct_helices_from_bool(std::shared_ptr<pairset> ps)
{
    std::vector<std::shared_ptr<Kinetics::pair>> active_pairs;
    std::vector<bool> result(heliset1->heliset_size, 0);
    // 1. Собираем все реально существующие пары
    for (int i = 0; i < exists_pairs.size(); ++i)
    {
        if (exists_pairs[i])
        {
            active_pairs.push_back(ps->get(i));
        }
    }

    if (active_pairs.empty())
        return result;

    // 2. Сортируем пары (важно для корректного поиска стеков)
    std::sort(active_pairs.begin(), active_pairs.end(), [](const auto &a, const auto &b)
              { return a->A < b->A; });
    std::vector<std::shared_ptr<helix>> dynamic_helices;

    // 3. Группируем смежные пары в спирали (Stacking)
    int startA = active_pairs[0]->A;
    int startD = active_pairs[0]->B;
    int lastA = startA;
    int lastB = startD;

    for (size_t i = 1; i <= active_pairs.size(); ++i)
    {
        // Проверяем непрерывность: i увеличивается, j уменьшается
        if (i < active_pairs.size() &&
            active_pairs[i]->A == lastA + 1 &&
            active_pairs[i]->B == lastB - 1)
        {

            lastA = active_pairs[i]->A;
            lastB = active_pairs[i]->B;
        }
        else
        {
            // Создаем временный объект спирали для расчетов петель и энергии
            // Используем вашу старую структуру: A, B (левая ветвь), C, D (правая ветвь)
            dynamic_helices.push_back(std::make_shared<helix>(startA, lastA, lastB, startD, main_sequence));

            if (i < active_pairs.size())
            {
                startA = active_pairs[i]->A;
                startD = active_pairs[i]->B;
                lastA = startA;
                lastB = startD;
            }
        }
    }
    for (int i = 0; i < dynamic_helices.size(); ++i)
    {
        bool flag = false;
        for (int j = 0; j < heliset1->heliset_size; ++j)
        {
            if (dynamic_helices[i]->A == heliset1->get(j)->A &&
                dynamic_helices[i]->B == heliset1->get(j)->B &&
                dynamic_helices[i]->C == heliset1->get(j)->C &&
                dynamic_helices[i]->D == heliset1->get(j)->D)
            {
                result[j] = 1;
                flag = true;
                break;
            }
        }
        if (flag == false)
        {
            // ВНИМАНИЕ: здесь происходит мутация ОБЩЕГО heliset.
            // В параллельном режиме (OpenMP) это гонка данных!
            // При мелкозернистом heliset (конструктор с флагом 0) все
            // возможные стеки сгенерированы заранее, и эта ветка должна быть
            // недостижима. Если сообщение появилось — соберитесь без
            // -fopenmp и разбирайтесь с генерацией спиралей.
#ifdef _OPENMP
#pragma omp critical(io)
#endif
            std::cerr << "ERROR: dynamic helix (" << dynamic_helices[i]->A
                      << ".." << dynamic_helices[i]->B << " "
                      << dynamic_helices[i]->C << ".." << dynamic_helices[i]->D
                      << ") not found in heliset — unsafe in parallel mode!\n";
            heliset1->add_helix(dynamic_helices[i]->A, dynamic_helices[i]->B, dynamic_helices[i]->C, dynamic_helices[i]->D, main_sequence);
            result.push_back(1);
        }
    }
    // exists = result;
    return result;
}
bool foldings::can_be_now_pairs(std::vector<int> not_now_pairs, std::vector<bool> buff_exists)
{
    for (int i = 0; i < not_now_pairs.size(); ++i)
    {
        if (exists_pairs[not_now_pairs[i]] == 1)
            return false;
    }
    return true;
}