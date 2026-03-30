#include <vector>
#include <string>
#include <memory>
#include <algorithm>
#include <map>
#include <cmath>
#include <iomanip>
#include "helix.hpp"
#include "heliset.hpp"
#include "folding.hpp"
#include "globals.hpp"
#include "structure.hpp"
#include <fstream>
#include <chrono>
#include "approxim.hpp"
//  #include <omp.h>
using namespace GlobalConstants;
void clear_files()
{
    std::ofstream file;

    file.open("output.txt", std::ios::trunc);
    file.close();

    file.open("logging.txt", std::ios::trunc);
    file.close();

    file.open("trajectory.txt", std::ios::trunc);
    file.close();

    file.open("run_info.txt", std::ios::trunc);
    file.close();
}
std::string reverseString(std::string text)
{
    std::string result_string;
    for (int i = text.length() - 1; i >= 0; --i)
    {
        result_string += text[i];
    }
    return result_string;
}
// Выводит Матрицу
void printMatrix(const std::vector<std::vector<int>> &matrix)
{
    for (const auto &row : matrix)
    {
        for (const auto &elem : row)
        {
            std::cout << elem << ' ';
        }
        std::cout << '\n';
    }
}
// Выводит петлю на экран в .() анотации
void print_Helix(helix helix, std::string sequence)
{
    for (int i = 0; i < sequence.length(); ++i)
    {
        if (helix.A <= i && helix.B >= i)
        {
            std::cout << "(";
        }
        else if (helix.C <= i && helix.D >= i)
        {
            std::cout << ")";
        }
        else
        {
            std::cout << ".";
        }
    }
    std::cout << "\n"
              << helix.energy;
}
void print_folding(foldings f, std::string seq)
{
    std::cout << f.bracket_dots(seq.length()) << "\n"
              << f.folding_energy << "\n";
}
void print_perehod(perehod &p, std::string seq)
{
    std::cout << p.structure->bracket_dots(seq.length())
              << "\n"
              << std::fixed << std::setprecision(2) << p.constant << "\n";
}
void print_vector(std::vector<bool> v)
{
    for (int i = 0; i < v.size(); ++i)
    {
        std::cout << v[i] << "\n";
    }
}
// Вывод
void print_in_file(std::string s)
{
    std::ofstream out("output.txt");

    // Проверяем, удалось ли открыть файл
    if (!out.is_open())
    {
        std::cerr << "Ошибка: не удалось открыть файл для записи!" << std::endl;
    }
    else
    {
        for (int i = 0; i < foldings_list.size(); ++i)
        {
            foldings_list[i]->normalize_graph();
            out << "======================================================FOLDING № " << i << "======================================================\n";
            out << foldings_list[i]->bracket_dots(s.length()) << "\n";
            out << "Folding Energy = " << foldings_list[i]->folding_energy << "\n";
            out << "Loops Energy = " << foldings_list[i]->loops_energy << "\n";
            out << "Metric = " << foldings_list[i]->metric << "\n";
            out << "Helises:\n";
            for (int j = 0; j < foldings_list[i]->exists.size(); ++j)
            {
                if (foldings_list[i]->exists[j] == 1)
                {
                    out << j << ", ";
                }
            }
            out << "\nPairs :";
            for (int j = 0; j < foldings_list[i]->pairs.size(); ++j)
            {
                out << foldings_list[i]->pairs[j].A << " : " << foldings_list[i]->pairs[j].B << ", ";
            }
            out << "\nLivetime = " << foldings_list[i]->livetime;
            out << "\nNumber of pairs = " << foldings_list[i]->number_of_pairs;
            out << "\nTime Graph : \n";
            for (int j = 0; j < foldings_list[i]->time_graph.size(); ++j)
            {
                out << foldings_list[i]->time_graph[j] << " ";
            }
            out << "\n";
        }
        out << std::endl;
        out.close();
    }
}
std::string helix_dot_brackets(std::shared_ptr<helix> h)
{
    std::string s;
    for (int i = 0; i < main_sequence.length(); ++i)
    {
        if (h->A <= i && h->B >= i)
        {
            s += "(";
        }
        else if (h->C <= i && h->D >= i)
        {
            s += ")";
        }
        else
        {
            s += ".";
        }
    }
    return s;
}
void print_heliset_into_file(std::shared_ptr<heliset> heliset1)
{
    std::ofstream out("heliset.txt");
    for (int i = 0; i < heliset1->helices.size(); ++i)
    {
        out << "Helix № " << i << "\n"
            << heliset1->helices[i]->A << "::" << heliset1->helices[i]->B << "  --  " << heliset1->helices[i]->C << "::" << heliset1->helices[i]->D << "\n"
            << "Energy = " << heliset1->helices[i]->energy << "\n"
            << helix_dot_brackets(heliset1->helices[i]) << "\n";
    }
    out << std::endl;
    out.close();
}
void print_pairset_into_file(std::shared_ptr<pairset> pairset1)
{
    std::ofstream out("pairset.txt");
    for (int i = 0; i < pairset1->pairs.size(); ++i)
    {
        out << "Pair № " << i << "\n"
            << pairset1->get(i)->A << "::" << pairset1->get(i)->B << "\n";
        for (int j = 0; j < main_sequence.length(); ++j)
        {
            if (j == pairset1->get(i)->A)
                out << "(";
            else if (j == pairset1->get(i)->B)
                out << ")";
            else
                out << ".";
        }
        out << "\n";
    }
    out << std::endl;
    out.close();
}
void make_logging_main(int n, std::chrono::milliseconds time, double hsize, double fsize, int count, int M)
{
    std::ofstream file("logging.txt", std::ios::app); // открываем в режиме добавления

    file << "\n======================================================\nNumber of run = " << n << "\n======================================================\nNumber of runs = " << "  " << M << "\n"
         << "Teta = " << Teta << "\nTime of first run = " << time.count() << "\nHeliset size = " << hsize << "\nNumber of foldings = " << fsize << "\nNumber of permutation = " << count << "\n";

    file.close(); // закрываем файл
}
void into_log_global_time(std::chrono::seconds time)
{
    std::ofstream file("logging.txt", std::ios::app); // открываем в режиме добавления

    file << "\n******************Global time  = " << time.count() << "********************";

    file.close(); // закрываем файл
}
void print_heliset(std::shared_ptr<heliset> heliset1)
{
    std::ofstream out("heliset_result.txt");
    for (int i = 0; i < heliset1->helices.size(); ++i)
    {
        heliset1->helices[i]->normalize_graph();
        out << "======================================================Helix № " << i << "======================================================\n"
            << heliset1->helices[i]->A << "::" << heliset1->helices[i]->B << "  --  " << heliset1->helices[i]->C << "::" << heliset1->helices[i]->D << "\n"
            << "Energy = " << heliset1->helices[i]->energy << "\n"
            << helix_dot_brackets(heliset1->helices[i]) << "\n";
        out << "Time Graph : \n";
        for (int j = 0; j < heliset1->helices[i]->time_graph.size(); ++j)
        {
            out << heliset1->helices[i]->time_graph[j] << " ";
        }
        out << "\n";
    }
    out << std::endl;
    out.close();
}
void to_lower_case(std::string &s)
{

    std::transform(s.begin(), s.end(), s.begin(),
                   [](unsigned char c)
                   { return std::tolower(c); });
}
int main(int argc, char *argv[])
{

    // =========================Обработка Флагов=========================
    clear_files();
    main_sequence = "ggcuuguagcucaggugguuagagcgcaccccugauaagggugaggucggugguucaguccacucaggccuacca";
    M = 100;
    Teta = 5;
    graph_step = 100;
    k_gr = 60;
    bool logs = false;
    bool traj = false;
    bool see = false;
    bool pairs = false;
    for (int i = 1; i < argc; ++i)
    {
        std::string arg = argv[i];

        if (arg == "-m" && i + 1 < argc)
        {
            try
            {
                M = std::stoi(argv[++i]);
            }
            catch (const std::exception &e)
            {
                std::cerr << "Ошибка: после -m должно быть число." << std::endl;
            }
        }
        else if (arg == "-step" && i + 1 < argc)
        {
            try
            {
                graph_step = std::stoi(argv[++i]);
            }
            catch (const std::exception &e)
            {
                std::cerr << "Ошибка: после -m должно быть число." << std::endl;
            }
        }
        else if (arg == "-t" && i + 1 < argc)
        {
            try
            {
                Teta = std::stod(argv[++i]);
            }
            catch (const std::exception &e)
            {
                std::cerr << "Ошибка: после -m должно быть число." << std::endl;
            }
        }
        else if (arg == "-seq" && i + 1 < argc)
        {
            main_sequence = argv[++i];
        }
        else if (arg == "-logs")
        {
            logs = true;
        }
        else if (arg == "-pairs")
        {
            pairs = true;
        }
        else if (arg == "-traj")
        {
            traj = true;
        }
        else if (arg == "-see")
        {
            see = true;
        }
        else if (arg == "-kgr" && i + 1 < argc)
        {
            try
            {
                k_gr = std::stoi(argv[++i]);
            }
            catch (const std::exception &e)
            {
                std::cerr << "Ошибка: после -m должно быть число." << std::endl;
            }
        }
        else if (arg == "-ribo" && i + 1 < argc)
        {
            ribo_speed = std::stod(argv[++i]);
        }
    }
    std::ofstream file("run_info.txt", std::ios::app);
    file << "Seq = " << main_sequence << "\nM = " << M << "\nTime = " << Teta;
    file << "\nRibo speed = " << ribo_speed 
     << "\nRibo footprint = " << ribo_footprint << "\n";
    file.close(); // закрываем файл
    to_lower_case(main_sequence);
    std::string sequence = main_sequence;
    // =========================Моделирование=========================
    auto heliset1 = std::make_shared<heliset>(sequence); // Heliset для крупнозернистого моделирования
    auto hell = std::make_shared<heliset>(sequence, 0);  // Heliset для мелкозернистого моделирования
    auto pairset1 = std::make_shared<pairset>();

    // =========================Тестовые Данные=========================
    std::cout << "Heliset size = " << heliset1->helices.size() << "\n";
    print_heliset_into_file(hell);
    std::cout << "Pairset size = " << pairset1->pairs.size() << "\n";
    print_pairset_into_file(pairset1);
    std::vector<bool> exists(pairset1->pairs.size(), false);
    // exists[2] = true;
    // exists[4] = true;
    // exists[4] = true;

    // std::cout << "Neighbors - ";
    // for (int i = 0; i < pairset1->potentialy_neibors[4].size(); ++i)
    // {
    //     std::cout << pairset1->potentialy_neibors[4][i] << " ";
    // }
    exists[2] = true;
    std::cout << "\n";
    foldings f = foldings(exists, hell, pairset1);
    print_folding(f, sequence);
    std::cout << "\n";
    f.generate_perehods_with_pairs();
    for (int i = 0; i < f.perehody.size(); ++i)
    {
        std::cout << f.perehody[i]->structure->bracket_dots(main_sequence.length())
                  << "\n"
                  << std::fixed << std::setprecision(2) << f.perehody[i]->constant << "\n";
    }
    std::cout << f.perehody.size() << "\n";

    // =========================Начало Моделирования=========================
    auto global_start = std::chrono::high_resolution_clock::now();

    std::cout << "Start Modeling\n";
    for (int i = 0; i < M; ++i)
    {
        if (pairs)
        {
            structure s = structure(hell, sequence.length(), "test", pairset1);
            if (i == 0)
                s.run_with_pairs(traj, traj, true);
            else
                s.run_with_pairs(traj, traj, false);
        }
        else
        {
            structure s = structure(heliset1, sequence.length(), "test", pairset1);
            if (i == 0)
                s.run(traj, traj, true);
            else
                s.run(traj, traj, false);
        }
        if (see)
            std::cout << "run #" << i << "\n";
    }
    auto global_end = std::chrono::high_resolution_clock::now();
    auto global_duration = std::chrono::duration_cast<std::chrono::seconds>(global_end - global_start);
    into_log_global_time(global_duration);
    std::sort(
        foldings_list.begin(),
        foldings_list.end(),
        [](const std::shared_ptr<foldings> &a,
           const std::shared_ptr<foldings> &b)
        {
            return a->time_graph[a->time_graph.size() - 1] > b->time_graph[b->time_graph.size() - 1]; // сортировка по возрастанию
        });
    if (!pairs)
    {
        for (int i = 0; i < foldings_list.size(); ++i)
        {
            foldings_list[i]->get_pairs();

            // Очищаем на всякий случай, если get_pairs этого не сделал
            foldings_list[i]->exists_pairs.clear();

            // Идем по ЭТАЛОННОМУ набору пар
            for (int j = 0; j < pairset1->pairset_size; ++j)
            {
                bool found = false;
                auto target = pairset1->get(j);

                // Ищем, есть ли эта пара в текущем фолдинге
                for (int k = 0; k < foldings_list[i]->pairs.size(); ++k)
                {
                    auto current = foldings_list[i]->pairs[k];
                    if ((current.A == target->A && current.B == target->B) ||
                        (current.B == target->A && current.A == target->B))
                    {
                        found = true;
                        break; // Нашли, дальше искать в k-цикле нет смысла
                    }
                }

                // Добавляем только ОДНО значение (1 или 0) для каждой пары из pairset1
                foldings_list[i]->exists_pairs.push_back(found ? 1 : 0);
            }

            // Считаем количество найденных пар
            foldings_list[i]->number_of_pairs = 0;
            for (int s = 0; s < foldings_list[i]->exists_pairs.size(); ++s)
            {
                foldings_list[i]->number_of_pairs += foldings_list[i]->exists_pairs[s];
            }
        }
    }
    for (int i = 0; i < foldings_list.size(); ++i)
    {
        int pairs0 = 0.0;
        double nucl = 0;
        for (int k = 0; k < foldings_list[0]->exists_pairs.size(); ++k)
        {
            if (foldings_list[0]->exists_pairs[k] == 1 && foldings_list[i]->exists_pairs[k] == 1)
            {
                nucl += 1;
            }
            if (foldings_list[0]->exists_pairs[k] == 1)
            {
                pairs0 += 1;
            }
        }
        // if(pairs0 == 0.0) std::cout << "\nДЕЛЕНИЕ НА НОЛИК ВОЗНЯ КАКАЯ-ТО\n";
        foldings_list[i]->metric = nucl / pairs0;
    }
    std::vector<double> metric_graph;
    print_in_file(sequence);

    std::ofstream file1("run_info.txt", std::ios::app); // открываем в режиме добавления
    double sum = 0.0;
    for (int j = 0; j < foldings_list[0]->time_graph.size(); ++j)
    {
        sum = 0.0;
        for (int i = 0; i < foldings_list.size(); ++i)
        {
            sum += foldings_list[i]->metric * foldings_list[i]->time_graph[j];
        }
        metric_graph.push_back(sum);
    }

    file1 << "\nMetric =";
    for (int i = 0; i < metric_graph.size(); ++i)
    {
        file1 << " " << metric_graph[i];
    }
    file1.close();
    int max_pairs = 0;
    for (int i = 0; i < foldings_list.size(); ++i)
    {
        if (foldings_list[i]->number_of_pairs > max_pairs)
        {
            max_pairs = foldings_list[i]->number_of_pairs;
        }
    }
    std::vector<double> probability_hist_pairs(max_pairs + 1, 0.0);
    for (int i = 0; i < foldings_list.size(); ++i)
    {
        probability_hist_pairs[foldings_list[i]->number_of_pairs] += foldings_list[i]->time_graph[5];
    }
    std::ofstream file2("run_info.txt", std::ios::app); // открываем в режиме добавления
    file2 << "\nPairs hist =";
    for (int i = 0; i < probability_hist_pairs.size(); ++i)
    {
        file2 << " " << probability_hist_pairs[i];
    }
    file2.close();
    // double bol3 = 0.0, bol2 = 0.0, prob3 = 0.0, prob2 = 0.0;
    // for(int i = 0; i < foldings_list.size(); ++i)
    // {
    //     if(foldings_list[i]->number_of_pairs == 3)
    //     {
    //         bol3 += get_Bolzman_factor(i);
    //         prob3 += get_approxim(i);
    //     }
    //     if(foldings_list[i]->number_of_pairs == 2)
    //     {
    //         bol2 += get_Bolzman_factor(i);
    //         prob2 += get_approxim(i);
    //     }
    // }
    // std::cout << "\n" << bol3/bol2 << " == " << prob3/prob2;

    std::cout << "\nStacionar metric = " << get_stacionar(0) << "\n";
    get_approxim(0);
    return 0;
}