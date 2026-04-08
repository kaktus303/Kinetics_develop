#include "structure.hpp"
#include "globals.hpp"
#include <iostream>
#include <fstream>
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
    // Генератор случайных чисел
    // static thread_local std::mt19937 gen(std::random_device{}());
    static std::mt19937 gen(std::random_device{}());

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
void structure::get_foldings_false()
{
    for (int i = 0; i < foldings_list.size(); ++i)
    {
        foldings_list[i]->checked = false;
    }
}
// Находит спирали которых не может быть в структуре
std::vector<int> structure::get_not_now_helices(int cur_lenght)
{
    std::vector<int> result;
    for (int i = 0; i < heliset1->heliset_size; ++i)
    {
        if (heliset1->get(i)->check_helix(cur_lenght) == false)
            result.push_back(i);
    }
    return result;
}
std::vector<int> structure::get_not_now_pairs(int cur_length, int rib_start, int rib_end)
{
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
    return result;
}
void renew_foldings_list(std::vector<int> not_now_helices)
{
    for (int i = 0; i < foldings_list.size(); ++i)
    {
        foldings_list[i]->make_now_perehods(not_now_helices);
    }
}
void renew_foldings_list_with_pairs(std::vector<int> not_now_pairs)
{
    for (int i = 0; i < foldings_list.size(); ++i)
    {
        foldings_list[i]->make_now_perehods_with_pairs(not_now_pairs);
    }
}
// Получаем время жизни структуры
double structure::get_Livetime(double lambda)
{
    // static thread_local std::mt19937 gen(std::random_device{}());
    static std::mt19937 gen(std::random_device{}());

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
// void structure::write_ribosome_position(double current_time, int rib_start, int rib_end, double folding_energy)
// {
//     if (!ribo_trajectory.is_open()  rib_start < 0  rib_end < 0)
//     {
//         return;
//     }

//     int center_nt = (rib_start + rib_end) / 2; // центр рибосомы
//     int center_codon = center_nt / 3;

//     ribo_trajectory << std::fixed
//                     << current_time << "\t"
//                     << center_nt << "\t"
//                     << center_codon << "\t"
//                     << folding_energy << "\n";
// }
void structure::run(bool logging, bool now_logging, bool end_flag)
{
    double LiveTime;
    GlobalCount = 0.0;
    // bool end_flag = true;
    time = 0.0;
    int cur_length = 0;
    int cur_length_old = -1;
    std::vector<int> not_now_helices;
    for (int i = 0; i < heliset_size; ++i)
        exists[i] = false;
    folding = std::make_shared<foldings>(exists, heliset1);

    while (time < Teta)
    {
        if (k_gr > 0)
            cur_length = (int)(k_gr * time);
        else
            cur_length = main_sequence.length();
        int index = 0;
        double total_rate = 0.0;
        if (cur_length != cur_length_old && cur_length <= main_sequence.length())
        {
            not_now_helices = get_not_now_helices(cur_length);
            if (cur_length == main_sequence.length() && end_flag == true)
            {
                print_lim_if_file(time);
                end_flag = false;
            }
            renew_foldings_list(not_now_helices);
        }

        index = get_index(folding, not_now_helices);
        folding = foldings_list[index];
        if (folding->now_perehody.size() == 0)
            LiveTime = 1.0 / k_gr;
        else
            LiveTime = get_Livetime(folding->total_rate);

        double time_start = time;
        double time_end = time + LiveTime;
        folding->livetime += LiveTime;
        for (int i = 0; i < heliset1->heliset_size; ++i)
        {
            if (folding->exists[i])
            {
                // #pragma omp atomic
                heliset1->helices[i]->add_to_graph(time_start, LiveTime);
            }
        }
        if (time + LiveTime > Teta)
            time_end = Teta;
        // #pragma omp atomic
        foldings_list[index]->add_to_graph(time_start, LiveTime);
        time = time_end;
        if (folding->now_perehody.size() != 0)
            folding = std::make_shared<foldings>(*(folding->now_perehody[chooseNextState(folding->now_consts)]->structure));
        GlobalCount++;
        cur_length_old = cur_length;

        // std::cout << "This is the end Time = " << time << " Gloabalcount = " << GlobalCount << "\n";
    }
}
void structure::run_with_pairs(bool logging, bool now_logging, bool end_flag)
{
    std::vector<int> rib_graph(graph_step, -500);
    double LiveTime;
    GlobalCount = 0.0;
    time = 0.0;
    int cur_length = 0;
    std::vector<bool> exists_pairs;
    int cur_length_old = -1;
    bool now_flag = end_flag;
    std::vector<int> not_now_pairs;
    for (int i = 0; i < pairset1->pairset_size; ++i)
        exists_pairs.push_back(false);

    folding = std::make_shared<foldings>(exists_pairs, heliset1, pairset1);

    while (time < Teta)
    {
        // if (k_gr > 0)
        //     cur_length = (int)(k_gr * time);
        // else
        //     cur_length = main_sequence.length();
        int index = 0;
        // double total_rate = 0.0;

        int rib_start = -1;
        int rib_end = -1;

        if (ribo_speed > 0.0)
        {
            rib_start = static_cast<int>(ribo_speed * time) - 15;
            if (rib_start >= static_cast<int>(main_sequence.length()))
                rib_start = -1; // рибосома уже вышла
            rib_end = std::min(static_cast<int>(main_sequence.length()) - 1,
                               rib_start + ribo_footprint - 1);
        }

        not_now_pairs = get_not_now_pairs(cur_length, rib_start, rib_end);
        index = get_index_with_pairs(folding, not_now_pairs);
        folding = foldings_list[index];
        folding->make_now_perehods_with_pairs(not_now_pairs);
        if (cur_length == static_cast<int>(main_sequence.length()) && end_flag)
        {
            end_flag = false;
        }
        // renew_foldings_list_with_pairs(not_now_pairs);

        if (k_gr > 0)
        {
            if (cur_length < main_sequence.length())
            {
                static std::mt19937 gen(std::random_device{}());
                double total_rate = folding->total_rate + k_gr;
                // Генерируем случайное число от 0 до sum
                std::uniform_real_distribution<> dis(0.0, total_rate);

                double r = dis(gen);
                if (r > folding->total_rate)
                {
                    cur_length += 1;
                    LiveTime = 1.0 / k_gr;
                    // renew_foldings_list_with_pairs(not_now_pairs);
                    // not_now_pairs = get_not_now_pairs(cur_length, rib_start, rib_end);
                    double time_start = time;
                    double time_end = time + LiveTime;
                    folding->livetime += LiveTime;
                    // LiveTime = 1.0/k_gr
                    if (time + LiveTime > Teta)
                        time_end = Teta;
                    foldings_list[index]->add_to_graph(time_start, LiveTime);
                    time = time_end;
                }
                else
                {
                    LiveTime = get_Livetime(folding->total_rate);
                    double time_start = time;
                    double time_end = time + LiveTime;
                    folding->livetime += LiveTime;

                    if (time + LiveTime > Teta)
                        time_end = Teta;
                    foldings_list[index]->add_to_graph(time_start, LiveTime);
                    time = time_end;
                    folding->make_now_perehods_with_pairs(not_now_pairs);
                    folding = std::make_shared<foldings>(*(folding->now_perehody[chooseNextState(folding->now_consts)]->structure));
                }
            }
            else
            {
                LiveTime = get_Livetime(folding->total_rate);
                folding->make_now_perehods_with_pairs(not_now_pairs);
                double time_start = time;
                double time_end = time + LiveTime;
                folding->livetime += LiveTime;

                if (time + LiveTime > Teta)
                    time_end = Teta;
                foldings_list[index]->add_to_graph(time_start, LiveTime);
                time = time_end;

                folding = std::make_shared<foldings>(*(folding->now_perehody[chooseNextState(folding->now_consts)]->structure));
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
        if (now_flag)
        {
            for (int i = 0; i < graph_step; ++i)
            {
                if (rib_graph[i] == -500 && time >= (Teta / graph_step) * i)
                {
                    rib_graph[i] = (int)(ribo_speed * time) - 15;
                    break;
                }
            }
        }
        //std::cout << "This is the end Time = " << time << " Gloabalcount = " << GlobalCount << " Folding = "<< folding->bracket_dots(main_sequence.length()) <<"\n";
    }
    std::cout << "\n***" << end_flag << "";
    if (now_flag)
    {
        std::ofstream file("run_info.txt", std::ios::app);

        file << "\nRib - ";
        for (int i = 0; i < graph_step; ++i)
        {
            file << rib_graph[i] << " ";
        }
        file.close(); // закрываем файл
    }
}