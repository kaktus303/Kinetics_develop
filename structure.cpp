#pragma once
#include "structure.hpp"
#include "globals.hpp"
// ======================== Компараторы ==========================

// Сравнение массивов bool
// struct Comparator_exists {
//     bool operator()(const std::vector<bool>& a, const std::vector<bool>& b) const {
//         for (int i = static_cast<int>(a.size()) - 1; i >= 0; --i) {
//             if (a[i] == b[i]) continue;
//             return b[i]; // если b[i] true, то a < b
//         }
//         return false;
//     }
// };

// // Сравнение векторов (по возрастанию)
// struct Comparator_vector {
//     bool operator()(const std::vector<int>& a, const std::vector<int>& b) const {
//         if (a.size() < b.size()) return true;
//         if (a.size() > b.size()) return false;
//         for (size_t i = 0; i < a.size(); ++i) {
//             if (a[i] != b[i]) return a[i] < b[i];
//         }
//         return false;
//     }
// };

// // Сравнение по времени (по убыванию)
// struct Comparator_time {
//     bool operator()(float a, float b) const {
//         return a > b;
//     }
// };

// // Сравнение по энергии (по возрастанию)
// struct Comparator_energy {
//     bool operator()(float a, float b) const {
//         return a < b;
//     }
// };

// ======================== Класс structure ==========================

// ======================== Конструктор ==========================

structure::structure(std::shared_ptr<heliset> in_heliset, int length,
                     const std::string &ID_val)
    : ID(ID_val)
{
    RNA_length = length;
    heliset1 = in_heliset;
    heliset_size = in_heliset->heliset_size;
    exists.assign(heliset_size, false);

    graph_3.assign(100, std::vector<double>(length, 0.0)); // rna1.graph_seq = 100 (пример)

    helix_rs2.resize(heliset_size);
    for (int i = 0; i < heliset_size; i++)
    {
        auto sh = in_heliset->get(i);
        helix_rs2[i] = sh->D;
    }
}
void print_exists(std::vector<bool> v)
{
    // std::cout <<"{";
    // for(int i = 0; i < v.size(); ++i)
    // {
    //     std::cout << v[i] << " ";
    // }
    // std::cout << "}";
}
int find_structure(foldings f)
{
    int flag = 1;
    for (int i = 0; i < foldings_list.size(); ++i)
    {
        for (int j = 0; j < f.exists.size(); ++j)
        {
            if (f.exists[j] != foldings_list[i]->exists[j])
            {
                flag = 0;
            }
        }
        if (flag == 1)
        {
            return i;
        }
        flag = 1;
    }
    return -1;
}

int structure::chooseNextState(const std::vector<double> &probabilities)
{
    if (probabilities.empty())
    {
        std::cerr << "Error: empty probability vector\n";
        return -1;
    }
    // Генератор случайных чисел
    static std::random_device rd;
    static std::mt19937 gen(rd());

    // Вычисляем сумму всех вероятностей (для нормализации, если нужно)
    double sum = std::accumulate(probabilities.begin(), probabilities.end(), 0.0);

    // Генерируем случайное число от 0 до sum
    std::uniform_real_distribution<> dis(0.0, sum);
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
// ======================== Метод run ==========================
double structure::get_Livetime(double lambda)
{
    static std::random_device rd;  // Источник энтропии
    static std::mt19937 gen(rd()); // Генератор случайных чисел

    std::exponential_distribution<double> dist(lambda); // Экспоненциальное распределение
    return dist(gen);                                   // Генерация случайного числа
}
void structure::run()
{
    GlobalCount = 0.0;
    using namespace std;

    time = 0.0;
    // 1️⃣ Начинаем с того, что нет ни одной спирали
    for (int i = 0; i < heliset_size; ++i)
        exists[i] = false;

    // 2️⃣ Создаём новую структуру foldings
    folding = std::make_shared<foldings>(exists, heliset1);

    // ======================================
    // 🔁 Основной цикл по времени
    while (time < Teta)
    {

        int index = 0;
        double total_rate = 0.0;

        index = find_structure(*folding);

        if (index == -1)
        {
            folding->generate_perehods();
            foldings_list.push_back(std::make_shared<foldings>(*folding));
            index = foldings_list.size() - 1;
        }
        folding = foldings_list[index];
        total_rate = 0.0;
        std::vector<double> now_consts(folding->perehody.size());
        for (int i = 0; i < folding->perehody.size(); ++i)
        {
            now_consts[i] = folding->perehody[i]->constant;
            total_rate += folding->perehody[i]->constant;
        }
        for (int i = 0; i < folding->perehody.size(); ++i)
        {
            now_consts[i] /= total_rate;
        }
       //std::cout << "folding->perehody.size() = " << folding->perehody.size() << "\n folding_list = " << foldings_list.size();
        
        double LiveTime = get_Livetime(total_rate);
        double time_start = time;
        double time_end = time + LiveTime;
        if (time + LiveTime > Teta)
            time_end = Teta;
        foldings_list[index]->add_to_graph(time_start, LiveTime);
        time = time_end;
        // Считаем переход
        // std::cout << "\n"<< chooseNextState(now_consts) << "\n";
        print_exists(folding->exists);
        folding = std::make_shared<foldings>(*(folding->perehody[chooseNextState(now_consts)]->structure));
        // cout << "ZOV + GOIDA " << GlobalCount << "\n";
        // 3️⃣ Находим текущий ExistIndex
        // ============================
        // Запоминаем время, когда выросла вся последовательность
        // ============================
        // Выполняем шаг в новое состояние

        // double LiveTime = step(time, folding);

        // 4️⃣ Получаем индексы существующих спиралей
        // exist_helises = folding.index_exists_true();

        // 5️⃣ Добавляем время в граф для спиралей (Graph 2)

        // double time_start = time;
        // double time_end = time + LiveTime;
        // if (time + LiveTime > Teta)
        //     time_end = Teta;

        // ==============================================
        // 📊 Заполняем граф последовательностей (Graph 3)

        // 6️⃣ Обновляем время

        // 7️⃣ Увеличиваем счётчик перестановок
        GlobalCount++;

        // 👀 Лог текущего состояния
        // cout << fixed << setprecision(3)
        //      << "t=" << time << " | pos=" << CurPos
        //      << " | helises=" << exist_helises.size()
        //      << " | LiveTime=" << LiveTime << endl;
    }

    // cout << "This is the end Teta = " << Teta << "Gloabalcount = " << GlobalCount << endl;
}
