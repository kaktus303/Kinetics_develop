// Петли, вторичная структура и время пребывания в каждом состоянии.
#include "folding.hpp"
#include <cmath>
#include <sstream>
#include <algorithm>
#include "globals.hpp"

/// Связывает замыкающую спираль с ветвями петли и вычисляет её энергию.
loop::loop(int in, const std::vector<int> &out, std::shared_ptr<heliset> input_heliset)
    : input_helix(in), output_helix(out), heliset1(input_heliset)
{
    energy_calculation();
}

/// Упорядочивает ветви перед вычислением промежутков между ними.
void loop::sort()
{
    std::sort(output_helix.begin(), output_helix.end());
}

/// Строит структуру по маске спиралей.
foldings::foldings(const std::vector<bool> exists1, std::shared_ptr<heliset> in_heliset)
    : heliset1(in_heliset), time_graph(graph_step, 0.0)
{
    heliset_size = heliset1->helices.size();
    perehody.resize(heliset_size);
    exists = exists1;
    loops_add();

    livetime = 0.0;
}

/// Копирует структуру и накопленные данные состояния.
foldings::foldings(const foldings &f)
    : perehody(f.perehody), active_transitions(f.active_transitions), livetime(f.livetime), heliset1(f.heliset1),
      pairset1(f.pairset1), heliset_size(f.heliset_size), total_rate(f.total_rate), folding(f.folding),
      folding_energy(f.folding_energy), loops_energy(f.loops_energy), exists(f.exists), exists_pairs(f.exists_pairs),
      time_graph(f.time_graph), now_consts(f.now_consts), number_of_pairs(f.number_of_pairs)
{
    // У копии может быть другой локальный каталог состояний.
    for (auto &transition : perehody)
        transition.destination = -1;
}

/// Восстанавливает спирали и петли из маски пар.
foldings::foldings(std::vector<bool> exists1, std::shared_ptr<heliset> in_heliset, std::shared_ptr<pairset> in_pairset)
    : heliset1(in_heliset), pairset1(in_pairset), time_graph(graph_step, 0.0)
{

    heliset_size = heliset1->heliset_size;
    perehody.resize(heliset_size);
    exists_pairs = exists1;
    if (exists.empty())
        exists = reconstruct_helices_from_bool(pairset1);
    loops_add();

    for (int i = 0; i < exists_pairs.size(); ++i)
        number_of_pairs += exists_pairs[i];

    livetime = 0.0;
}

/// Находит ветви каждой петли и повторно использует петли из кэша потока.
void foldings::loops_add()
{
    folding.clear();

    // Вектор-ключ для поиска в loops_list
    std::vector<int> key;

    for (int i = 0; i < heliset_size; ++i)
    {
    }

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

            // Проверяем, есть ли уже такая петля в loops_list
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

                loops_list[key] = loop_ptr;
                folding.push_back(loop_ptr);
            }
        }
    }

    energy_calculation();
}

/// Кодирует спаренные позиции скобками, свободные позиции точками.
std::string foldings::bracket_dots(int sequence_length)
{
    std::vector<char> output_folding(sequence_length, '.'); // все точки

    std::vector<int> slid_index;                           // индексы скользящих петель
    std::vector<int> exists_helises = index_exists_true(); // индексы существующих спиралей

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

    std::ostringstream slid_helises_stream;

    std::string result(output_folding.begin(), output_folding.end());

    if (!slid_index.empty())
    {
        result += "\t" + slid_helises_stream.str();
    }

    return result;
}

/// Возвращает индексы спиралей, присутствующих в структуре.
std::vector<int> foldings::index_exists_true()
{
    std::vector<int> idx;
    for (int i = 0; i < (int)exists.size(); ++i)
        if (exists[i])
            idx.push_back(i);
    return idx;
}

/// Находит непосредственно вложенные спирали для построения петли.
std::vector<int> foldings::upper_helix(int k)
{
    std::vector<int> upper; // список спиралей, находящихся выше рассматриваемой

    // получаем текущую спираль
    std::shared_ptr<helix> sh_k = heliset1->get(k);
    int l = sh_k->A;
    int r = sh_k->D;

    if (energy_model == TURNER_2004)
    {
        // Каталоги спиралей могут быть отсортированы по A или по D. При обходе
        // слева направо за каждой прямой ветвью пропускаем все её вложенные петли.
        auto active = index_exists_true();
        std::sort(active.begin(), active.end(), [&](int a, int b) {
            return heliset1->get(a)->A < heliset1->get(b)->A;
        });
        for (int i : active)
        {
            const auto &h = heliset1->helices[i];
            if (h->A > l && h->D < r)
            {
                upper.push_back(i);
                l = h->D;
            }
        }
        return upper;
    }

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

/// Распределяет время пребывания между пересечёнными интервалами графика.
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
        }
    }
    else
    {
        // Состояние пересекает границы бинов
        // 1. Добавляем кусочек в первый бин
        if (bin_start < graph_step)
        {
            time_graph[bin_start] += (dt * (bin_start + 1) - CurrTime);
        }
        // 2. Заполняем промежуточные бины целиком
        for (int i = bin_start + 1; i < bin_end && i < graph_step; ++i)
        {
            time_graph[i] += dt;
        }

        // 3. Добавляем остаток в последний бин
        if (bin_end < graph_step)
        {
            time_graph[bin_end] += (EndTime - dt * bin_end);
        }
    }
}

/// Переводит накопленные времена в вероятности и добавляет начальную точку.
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
    std::cerr << "WARNING: normalize_graph() - unexpected time_graph size = " << time_graph.size() << " (expected "
              << original_expected << " or " << original_expected + 1 << ")\n";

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

/// Объединяет смежные пары в стеки и сопоставляет их каталогу спиралей.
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
    std::sort(active_pairs.begin(), active_pairs.end(), [](const auto &a, const auto &b) { return a->A < b->A; });
    std::vector<std::shared_ptr<helix>> dynamic_helices;

    // 3. Группируем смежные пары в спирали (Stacking)
    int startA = active_pairs[0]->A;
    int startD = active_pairs[0]->B;
    int lastA = startA;
    int lastB = startD;

    for (size_t i = 1; i <= active_pairs.size(); ++i)
    {
        // Проверяем непрерывность: i увеличивается, j уменьшается
        if (i < active_pairs.size() && active_pairs[i]->A == lastA + 1 && active_pairs[i]->B == lastB - 1)
        {

            lastA = active_pairs[i]->A;
            lastB = active_pairs[i]->B;
        }
        else
        {
            // Создаем временный объект спирали для расчетов петель и энергии
            // Координаты спирали: A, B (левая ветвь), C, D (правая ветвь)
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
            if (dynamic_helices[i]->A == heliset1->get(j)->A && dynamic_helices[i]->B == heliset1->get(j)->B &&
                dynamic_helices[i]->C == heliset1->get(j)->C && dynamic_helices[i]->D == heliset1->get(j)->D)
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
            std::cerr << "ERROR: dynamic helix (" << dynamic_helices[i]->A << ".." << dynamic_helices[i]->B << " "
                      << dynamic_helices[i]->C << ".." << dynamic_helices[i]->D
                      << ") not found in heliset — unsafe in parallel mode!\n";
            heliset1->add_helix(dynamic_helices[i]->A, dynamic_helices[i]->B, dynamic_helices[i]->C,
                                dynamic_helices[i]->D, main_sequence);
            result.push_back(1);
        }
    }

    return result;
}
