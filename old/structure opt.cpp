#pragma once
#include "structure.hpp"
#include "globals.hpp"
#include <iostream>
#include <fstream>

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
int structure::chooseNextState(const std::vector<double> &probabilities)
{
    // if (probabilities.empty())
    // {
    //     std::cerr << "Error: empty probability vector\n";
    //     return -1;
    // }
    // Генератор случайных чисел
    static std::random_device rd;
    static std::mt19937 gen(rd());

    // Вычисляем сумму всех вероятностей (для нормализации, если нужно)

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
// ======================== Метод run ==========================
double structure::get_Livetime(double lambda)
{
    static std::random_device rd;  // Источник энтропии
    static std::mt19937 gen(rd()); // Генератор случайных чисел

    std::exponential_distribution<double> dist(lambda); // Экспоненциальное распределение
    return dist(gen);                                   // Генерация случайного числа
}
void make_logging(std::shared_ptr<foldings> folding, double time, double now_time)
{
    std::ofstream file("trajectory.txt", std::ios::app); // открываем в режиме добавления

    file << "Now time = " << "  " << now_time << "   " << "time = " << time << "   " << folding->bracket_dots(main_sequence.length()) << "\n";

    file.close(); // закрываем файл
}
void structure::run(bool logging, bool now_logging)
{
    static std::random_device rd;  // Источник энтропии
    static std::mt19937 gen(rd()); // Генератор случайных чисел
    GlobalCount = 0.0;
    using namespace std;

    time = 0.0;
    // 1️⃣ Начинаем с того, что нет ни одной спирали
    for (int i = 0; i < heliset_size; ++i)
        exists[i] = false;

    // 2️⃣ Создаём новую структуру foldings
    folding = std::make_shared<foldings>(exists, heliset1);
    if (logging || now_logging)
        std::ofstream file("trajectory.txt", std::ios::trunc);
    // ======================================
    // 🔁 Основной цикл по времени
    while (time < Teta)
    {
        int index = 0;
        double total_rate = 0.0;

        index = get_index(folding);

        folding = foldings_list[index];
        // total_rate = 0.0;
        // std::vector<double> now_consts(folding->perehody.size());
        // for (int i = 0; i < folding->perehody.size(); ++i)
        // {
        //     now_consts[i] = folding->perehody[i]->constant;
        //     total_rate += folding->perehody[i]->constant;
        // }
        // for (int i = 0; i < folding->perehody.size(); ++i)
        // {
        //     now_consts[i] /= total_rate;
        // }
        // std::cout << "folding->perehody.size() = " << folding->perehody.size() << "\n folding_list = " << foldings_list.size();
        std::exponential_distribution<double> dist(folding->total_rate);
        // double LiveTime = get_Livetime(folding->total_rate);
        double LiveTime = dist(gen);
        double time_start = time;
        double time_end = time + LiveTime;
        if (time + LiveTime > Teta)
            time_end = Teta;
        foldings_list[index]->add_to_graph(time_start, LiveTime);
        time = time_end;
        // Считаем переход
        // std::cout << "\n"<< chooseNextState(now_consts) << "\n";
        std::uniform_real_distribution<> dis(0.0, 1.0);
        double r = dis(gen);
        int next_state =  folding->now_consts.size() - 1;
        // Выбираем состояние
        double cumulative = 0.0;
        for (size_t i = 0; i < folding->now_consts.size(); ++i)
        {
            cumulative += folding->now_consts[i];
            if (r <= cumulative)
            {
                next_state = i;
            }
        }
        folding = std::make_shared<foldings>(*(folding->perehody[next_state]->structure));
        if (logging || now_logging)
            make_logging(folding, time, LiveTime);
        GlobalCount++;
    }

    cout << "This is the end Teta = " << Teta << "Gloabalcount = " << GlobalCount << endl;
}
