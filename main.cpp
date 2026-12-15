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
#ifdef _OPENMP
#include <omp.h>
#endif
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

    file.open("rib_passed.txt", std::ios::trunc);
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
// void print_perehod(perehod &p, std::string seq)
// {
//     std::cout << p.structure->bracket_dots(seq.length())
//               << "\n"
//               << std::fixed << std::setprecision(2) << p.constant << "\n";
// }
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
#include <iostream>
#include <iomanip>
#include <vector>
#include <cmath>

void calculate_folding_temporal_variance(double threshold_time)
{
    // 1. Проверяем, что список состояний не пуст и целевое состояние существует
    if (foldings_list.size() <= 1)
    {
        std::cout << "Ошибка: foldings_list не содержит состояние с индексом 1.\n";
        return;
    }

    // ВНИМАНИЕ: Замените 'graph_time' на реальное имя вектора внутри вашего класса foldings!
    // Например, если у вас там вектор называется 'graph' или 'time_profile', укажите его.
    const std::vector<double> &target_graph = foldings_list[0]->time_graph;

    if (target_graph.empty())
    {
        std::cout << "Ошибка: График времени для folding 1 пуст.\n";
        return;
    }

    // 2. Рассчитываем шаг времени (так же, как у вас в run_with_pairs)
    double time_per_step = Teta / graph_step;

    // 3. Находим стартовый индекс, соответствующий пороговому времени (например, 0.5 сек)
    size_t start_idx = static_cast<size_t>(threshold_time / time_per_step);

    // Защита от выхода за границы массива
    if (start_idx >= graph_step)
    {
        std::cout << "Ошибка: Пороговое время " << threshold_time
                  << " сек выходит за пределы времени симуляции Teta (" << Teta << " сек).\n";
        return;
    }

    // 4. Считаем среднее значение (математическое ожидание) на усеченном интервале
    double sum = 0.0;
    size_t count = 0;

    for (size_t i = start_idx; i < graph_step; ++i)
    {
        sum += target_graph[i];
        count++;
    }

    if (count == 0)
        return; // На всякий случай
    double mean = sum / count;

    // 5. Считаем выборочную дисперсию для этих элементов
    double sq_sum = 0.0;
    for (size_t i = start_idx; i < graph_step; ++i)
    {
        double diff = target_graph[i] - mean;
        sq_sum += diff * diff;
    }

    // Используем count - 1 для несмещенной дисперсии.
    // Если элементов очень много, можно делить просто на count (принципиальной разницы не будет)
    double variance = (count > 1) ? (sq_sum / (count - 1)) : 0.0;

    // 6. Вывод результатов в консоль
    std::cout << "\n=== ВРЕМЕННАЯ СТАТИСТИКА ДЛЯ FOLDING 1 ===" << std::endl;
    std::cout << "Анализируемый интервал времени: [" << threshold_time << " ; " << Teta << "] сек." << std::endl;
    std::cout << "Стартовый индекс в массиве: " << start_idx << " из " << graph_step << std::endl;
    std::cout << "Количество точек для анализа: " << count << std::endl;
    std::cout << "Среднее значение вероятности на этом интервале: " << mean << std::endl;
    std::cout << "Дисперсия (Variance) чисел в массиве: " << variance << std::endl;
    std::cout << "Стандартное отклонение (Sigma): " << std::sqrt(variance) << std::endl;
    std::cout << "=========================================\n"
              << std::endl;
}
int main(int argc, char *argv[])
{

    // std::vector<double> rib_graph(graph_step, -500);
    // =========================Обработка Флагов=========================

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
        else if (arg == "-temp" && i + 1 < argc)
        {
            try
            {
                set_temperature(std::stod(argv[++i]));
            }
            catch (const std::exception &e)
            {
                std::cerr << "Ошибка: после -temp должно быть число (температура в °C)." << std::endl;
            }
        }
        else if (arg == "-energy" && i + 1 < argc)
        {
            // Выбор энергетической модели: old (исходная) или new (AskDesign)
            std::string v = argv[++i];
            if (v == "old")
                energy_model = 0;
            else if (v == "new")
                energy_model = 1;
            else
                std::cerr << "Ошибка: после -energy должно быть old или new." << std::endl;
        }
    }
    try
    {
        loadConfig("config.txt");
    }
    catch (const std::exception &error)
    {
        std::cerr << "Ошибка конфигурации: " << error.what() << '\n';
        return 1;
    }
    clear_files();
    std::ofstream file("run_info.txt", std::ios::app);
    file << "Seq = " << main_sequence << "\nM = " << M << "\nTime = " << Teta;
    file << "\nTemperature = " << T_celsius << " C (" << T << " K)"
         << "\nEnergy model = " << (energy_model == 0 ? "old" : "new (AskDesign/Jaeger-Turner)")
         << "\nRibo speed = " << ribo_speed
         << "\nRibo footprint = " << ribo_footprint << "\n";
    file.close(); // закрываем файл
    to_lower_case(main_sequence);
    std::string sequence = main_sequence;
    rib_graph.assign(graph_step, 0.0);
    grow_graph.assign(graph_step, 0.0);
    // Внутри structure::structure(...)
    distance_graph.assign(graph_step, 0.0);
    // В конструкторе
    // В конструкторе structure::structure
    poly_hists_global.assign(3, std::vector<double>(main_sequence.length() + 1, 0.0));
    ribo_hists_global.assign(3, std::vector<double>(main_sequence.length() + 1, 0.0));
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
    // exists[2] = true;
    std::cout << "\n";
    // foldings f = foldings(exists, hell, pairset1);
    // print_folding(f, sequence);
    std::cout << "\n";
    // f.generate_perehods_with_pairs();
    //  for (int i = 0; i < f.perehody.size(); ++i)
    //  {
    //      std::cout << f.perehody[i]->structure->bracket_dots(main_sequence.length())
    //                << "\n"
    //                << std::fixed << std::setprecision(2) << f.perehody[i]->constant << "\n";
    //  }
    // std::cout << f.perehody.size() << "\n";
    //  for (int i = 0; i < pairset1->chained_pairs[23].size(); ++i)
    //  {
    //      std::cout << "\n"
    //                << pairset1->chained_pairs[23][i];
    //  }

    // =========================Начало Моделирования=========================
    auto global_start = std::chrono::high_resolution_clock::now();

    std::cout << "Start Modeling\n";
    // ====================================================================
    // M независимых прогонов распараллелены через OpenMP.
    // Каждый поток владеет собственными кэшами состояний (thread_local,
    // см. globals.hpp), поэтому горячий цикл идёт без блокировок.
    // Общие данные (heliset/pairset, конфиг) только читаются.
    // Запись в общие графы и файлы — в critical-секциях (structure.cpp).
    // Число потоков: переменная окружения OMP_NUM_THREADS (по умолчанию =
    // числу ядер). Без -fopenmp код работает последовательно, как раньше.
    // ====================================================================
    // Длительность каждой траектории — диагностика балансировки нагрузки.
    // Если одна траектория намного длиннее остальных, она ограничивает
    // ускорение: время запуска не может быть меньше самой долгой траектории
    // ни при каком числе потоков (T_N >= max_i t_i).
    std::vector<double> run_times;
    long long out_of_range_checks = 0;
#pragma omp parallel reduction(+:out_of_range_checks)
    {
#pragma omp for schedule(dynamic) nowait
        for (int i = 0; i < M; ++i)
        {
            now_run = i;
            auto run_start = std::chrono::steady_clock::now();
            structure s = structure(hell, sequence.length(), "test", pairset1);
            s.run_with_pairs(traj, traj, i == 0);
            out_of_range_checks += s.out_of_range_checks;
            double run_sec = std::chrono::duration<double>(
                                 std::chrono::steady_clock::now() - run_start)
                                 .count();
#pragma omp critical(io)
            {
                run_times.push_back(run_sec);
                if (see)
                    // std::endl, а не "\n": принудительный flush, чтобы прогресс
                    // был виден сразу, а не пачкой в конце (важно при редиректе вывода)
                    std::cout << "run #" << i << "  (" << run_sec << " s)" << std::endl;
            }
        }
        // Сливаем пространство состояний потока в общий список
#pragma omp critical(merge_states)
        merge_thread_foldings();
    }
    // Дальнейшая пост-обработка работает с объединённым списком состояний
    if (out_of_range_checks)
        std::cout << "check_exist_pair massive out: " << out_of_range_checks << "\n";
    foldings_list = merged_foldings_list;

    // Статистика длительности траекторий
    if (!run_times.empty())
    {
        std::vector<double> rt = run_times;
        std::sort(rt.begin(), rt.end());
        double sum = 0.0;
        for (double v : rt)
            sum += v;
        std::cout << "\nTrajectory times (s): min = " << rt.front()
                  << "  median = " << rt[rt.size() / 2]
                  << "  mean = " << (sum / rt.size())
                  << "  max = " << rt.back()
                  << "  (самая долгая = " << (sum > 0 ? rt.back() / sum * 100 : 0)
                  << "% всей работы)\n";
        // Суммарная CPU-работа. Сравнение этого числа при 1 и N потоках
        // показывает, растёт ли объём работы от распараллеливания
        // (дублирование thread_local-кэшей) или работа та же, но ядра
        // просто медленнее под нагрузкой (частота, HT, память).
        std::cout << "Total CPU work = " << sum
                  << " s  (сравни с wall time: wall * потоки / CPU work = эффективность ядер)\n";
    }
    // Размеры и hit-rate общих шардированных кэшей (диагностика footprint'а)
    print_cache_stats();
    auto global_end = std::chrono::high_resolution_clock::now();
    auto global_duration = std::chrono::duration_cast<std::chrono::seconds>(global_end - global_start);
    into_log_global_time(global_duration);
    // ========================= ПОСТ-ОБРАБОТКА =========================
    std::cout << "\nSorting foldings_list by time... Total foldings: " << foldings_list.size() << std::endl;

    std::sort(foldings_list.begin(), foldings_list.end(),
              [](const std::shared_ptr<foldings> &a, const std::shared_ptr<foldings> &b)
              {
                  return a->time_graph.back() > b->time_graph.back();
              });

    std::cout << "Normalizing all time_graphs...\n";
    for (auto &f : foldings_list)
    {
        f->normalize_graph();
    }

    // Защита: проверяем размеры всех time_graph
    size_t expected_size = static_cast<size_t>(graph_step) + 1; // после normalize
    for (size_t i = 0; i < foldings_list.size(); ++i)
    {
        if (foldings_list[i]->time_graph.size() != expected_size)
        {
            std::cerr << "WARNING: folding " << i << " has wrong time_graph size = "
                      << foldings_list[i]->time_graph.size()
                      << " (expected " << expected_size << ")\n";
        }
    }

    // Метрики
    for (int i = 0; i < foldings_list.size(); ++i)
    {
        int pairs0 = 0;
        double nucl = 0.0;
        for (int k = 0; k < foldings_list[0]->exists_pairs.size(); ++k)
        {
            if (foldings_list[0]->exists_pairs[k] == 1)
            {
                pairs0++;
                if (foldings_list[i]->exists_pairs[k] == 1)
                    nucl += 1;
            }
        }
        if (pairs0 > 0)
            foldings_list[i]->metric = nucl / pairs0;
        else
            foldings_list[i]->metric = 0.0;
    }

    print_in_file(sequence);

    // Метрика по времени
    std::vector<double> metric_graph;
    std::ofstream file1("run_info.txt", std::ios::app);

    size_t tg_size = foldings_list.empty() ? 0 : foldings_list[0]->time_graph.size();

    std::cout << "Building metric_graph, tg_size = " << tg_size << std::endl;

    for (size_t j = 0; j < tg_size; ++j)
    {
        double sum = 0.0;
        for (const auto &f : foldings_list)
        {
            if (j < f->time_graph.size())
                sum += f->metric * f->time_graph[j];
        }
        metric_graph.push_back(sum);
    }

    file1 << "\nMetric =";
    for (double val : metric_graph)
        file1 << " " << val;
    file1.close();

    // Pairs hist
    int max_pairs = 0;
    for (const auto &f : foldings_list)
        if (f->number_of_pairs > max_pairs)
            max_pairs = f->number_of_pairs;

    std::vector<double> probability_hist_pairs(max_pairs + 1, 0.0);
    for (const auto &f : foldings_list)
    {
        if (f->number_of_pairs < probability_hist_pairs.size() && f->time_graph.size() > 5)
            probability_hist_pairs[f->number_of_pairs] += f->time_graph[5];
    }

    std::ofstream file2("run_info.txt", std::ios::app);
    file2 << "\nPairs hist =";
    for (double v : probability_hist_pairs)
        file2 << " " << v;
    file2 << "\nRib - ";
    for (int i = 0; i < graph_step; ++i)
    {
        file2 << rib_graph[i] / M << " ";
    }
    file2 << "\nLeanght - ";
    for (int i = 0; i < graph_step; ++i)
    {
        file2 << grow_graph[i] / M
              << " ";
    }
    file2 << "\nDist - ";
    for (int i = 0; i < graph_step; ++i)
    {
        file2 << distance_graph[i] / M
              << " ";
    }

    file2.close();
    double interval_duration = Teta / 3.0;
    for (int k = 0; k < 3; ++k)
    {
        std::ofstream file3("ribo_hist_interval_" + std::to_string(k) + ".txt");

        for (int i = 0; i <= main_sequence.length(); ++i)
        {
            // Нормируем: накопленное время / (кол-во прогонов * время окна)
            double probability = ribo_hists_global[k][i] / (M * interval_duration);

            // Записываем: Координата | Вероятность
            file3 << i << "\t" << probability << "\n";
        }
        file3.close();
    }
    for (int k = 0; k < 3; ++k)
    {
        std::ofstream file("poly_hist_interval_" + std::to_string(k) + ".txt");
        for (int i = 0; i <= main_sequence.length(); ++i)
        {
            // Нормировка: накопленное время / (кол-во запусков * длительность интервала)
            double prob = poly_hists_global[k][i] / (M * interval_duration);
            file << i << "\t" << prob << "\n";
        }
        file.close();
    }

    std::cout << "\nStacionar metric = " << get_stacionar(0) << "\n";
    std::cout << "Calling get_approxim(0)...\n";
    get_approxim(0);
    std::cout << "get_approxim finished.\n";

    std::cout << "\nProgram finished successfully.\n";
    calculate_folding_temporal_variance(0.5);
    std::cout << "\nNumber of algoright ierations = " << global_iter << "\n";
    return 0;
}