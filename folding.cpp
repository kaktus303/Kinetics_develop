#include "folding.hpp"
#include <cmath>
#include <sstream>
#include <algorithm>
#include "globals.hpp"
//================= LOOP ==================

loop::loop(int in, const std::vector<int> &out, std::shared_ptr<heliset> input_heliset)
    : input_helix(in), output_helix(out), heliset1(input_heliset)
{
    energy_calculation();
}

void loop::sort()
{
    std::sort(output_helix.begin(), output_helix.end());
}

//================= FOLDINGS ==================

foldings::foldings(const std::vector<bool> exists1, std::shared_ptr<heliset> in_heliset)
    : heliset1(in_heliset),
      time_graph(GlobalConstants::graph_step, 0.0)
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
      perehody(f.perehody)
{
}

//-----------------------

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
                loop_ptr->output_helix.clear(); // аналог output_helix = null;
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

    if (!slid_index.empty())
    {
        // убираем дубликаты индексов
        std::sort(slid_index.begin(), slid_index.end());
        slid_index.erase(std::unique(slid_index.begin(), slid_index.end()), slid_index.end());

        for (int idx : slid_index)
        {
            std::shared_ptr<slid_helix> helix1 = heliset1->slid_heliset_array[idx];
            if (!helix1)
                continue;

            slid_helises_stream << helix1->toString(); // добавляем строковое описание

            // Левая и правая пары плеч
            for (int j = helix1->A1; j <= helix1->B1 && j < sequence_length; ++j)
                output_folding[j] = '(';
            for (int j = helix1->C1; j <= helix1->D1 && j < sequence_length; ++j)
                output_folding[j] = ')';
            for (int j = helix1->A2; j <= helix1->B2 && j < sequence_length; ++j)
                output_folding[j] = '(';
            for (int j = helix1->C2; j <= helix1->D2 && j < sequence_length; ++j)
                output_folding[j] = ')';
        }
    }

    // 5️⃣ Формируем финальную строку
    std::string result(output_folding.begin(), output_folding.end());

    if (!slid_index.empty())
    {
        result += "\t" + slid_helises_stream.str();
    }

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
                r = sh_i->B; // обновляем правую границу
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
// void foldings::add_to_graph(double CurrTime, double LiveTime)
// {
//     // Начало и конец жизни структуры
//     double time_start = CurrTime;
//     double time_end = std::min(CurrTime + LiveTime, Teta);

//     // Индексы в массиве графика
//     int n_start = static_cast<int>((graph_step * time_start) / Teta);
//     int n_end = static_cast<int>((graph_step * time_end) / Teta);

//     for (int i = n_start; i <= n_end; ++i)
//     {
//         double next_time = 0.0;

//         if (i + 1 < graph_step)
//         {
//             next_time = ((i + 1) * Teta) / graph_step;
//         }
//         else
//         {
//             double delta = (time_end > Teta) ? (Teta - time_start) : (time_end - time_start);
//             time_graph[graph_step - 1] += delta;
//             break;
//         }

//         if (next_time > time_end)
//         {
//             // Добавляем оставшийся интервал времени к текущему элементу графика
//             time_graph[i] += (time_end - time_start);
//         }
//         else
//         {
//             time_graph[i] += (next_time - time_start);
//             time_start = next_time; // сдвигаем начало
//         }
//         time_graph[i] = (time_graph[i] / (M));
//         // System.out.println(graph_1[i]);
//         // delim na shag, chtoby poluchilas' veroyatnost'
//         time_graph[i] = (time_graph[i] / (Teta / graph_step));
//     }
// }
void foldings::add_to_graph(double CurrTime, double LiveTime)
{
    double time_start = CurrTime;
    double time_end = std::min(CurrTime + LiveTime, Teta);

    int n_start = static_cast<int>((graph_step * time_start) / Teta);
    int n_end   = static_cast<int>((graph_step * time_end) / Teta);

    if (n_start >= graph_step) return;

    for (int i = n_start; i <= n_end && i < graph_step; ++i)
    {
        double next_time = ((i + 1) < graph_step)
                            ? ((i + 1) * Teta) / graph_step
                            : Teta;

        double delta = std::min(next_time, time_end) - time_start;
        if (delta <= 0) break;

        time_graph[i] += delta;
        time_start = next_time;
    }
}
void foldings::normalize_graph()
{
    double dt = Teta / graph_step;
    for (double &v : time_graph)
    {
        v /= (M * dt);
    }
}