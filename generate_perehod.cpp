#include "perehod.hpp"
#include <memory>
#include <vector>
#include <iostream>
#include <cmath>
#include <chrono>
void foldings::generate_perehods_with_pairs()
{
    auto start_time = std::chrono::high_resolution_clock::now();
    // std::cout << "go go go\n";
    //  Очистим старые переходы
    perehody.clear();
    std::vector<bool> new_exists;
    double k;
    now_consts.clear();
    // total_rate = 0.0;
    //   Генерация новых спиралей
    //  std::cout << "Start Generating " << pairset1->pairset_size << "\n";
    for (int i = 0; i < pairset1->pairset_size; ++i)
    {
        // std::cout << "Check pair " << i << "\n";
        bool neibour = 0;
        if (!exists_pairs[i])
        {
            // Проверяем совместимость с уже существующими спиралями
            bool allow = true;
            for (int j = 0; j < pairset1->pairset_size; ++j)
            {
                if (exists_pairs[j] && pairset1->Compatible[i][j] == 0)
                {
                    allow = false;
                    break;
                }
            }

            if (!allow)
                continue;
            for (int j = 0; j < pairset1->potentialy_neibors[i].size(); ++j)
            {
                if (exists_pairs[pairset1->potentialy_neibors[i][j]] == 1)
                {
                    neibour = 1;
                }
            }
            // Создаём новую конфигурацию с добавленной спиралью
            new_exists = exists_pairs;
            new_exists[i] = true;

            foldings temp_state(new_exists, heliset1, pairset1);
            // Константа перехода (энергия образования)
            if (neibour == 1)
            {
                // std::cout << "Zashly v sosedey\n";
                k = k0;
            }
            else
            {
                k = k0 *
                    exp((folding_energy - temp_state.folding_energy) / RT);
            } // std::cout << "Created helix " << i << " formation, energy: " << k << "\n";

            // Сразу создаём shared_ptr
            perehody.emplace_back(i, true, k);
        }
    }
    // std::cout<< "Destroy heisec\n";
    //   Разрушение существующих спиралей
    for (int i = 0; i < pairset1->pairset_size; ++i)
    {
        int neibour = 0;
        if (exists_pairs[i])
        {
            // std::cout << "Destroying helix " << i << "\n";
            for (int j = 0; j < pairset1->potentialy_neibors[i].size(); ++j)
            {
                if (exists_pairs[pairset1->potentialy_neibors[i][j]] == 1)
                {
                    neibour += 1;
                }
            }
            if (neibour >= 2)
            {
                continue;
            }
            new_exists = exists_pairs;
            new_exists[i] = false;

            foldings temp_state(new_exists, heliset1, pairset1);
            if (neibour == 1)
            {
                k = k0 *
                    exp((folding_energy - temp_state.folding_energy) / RT);
                // std::cout << "K = " << ((folding_energy - loops_energy) - (next_state->folding_energy - next_state->loops_energy)) << "\n";
            }
            else
            {
                k = k0;
            }
            // Константа расплетания — абсолютная величина энергии

            // std::cout << "Konst =  " << (folding_energy-loops_energy) - (next_state->folding_energy - next_state->loops_energy) / RT << '\n';
            perehody.emplace_back(i, false, k);
        }
    }
    auto end_time = std::chrono::high_resolution_clock::now();
    double ms = std::chrono::duration<double, std::milli>(end_time - start_time).count();

    static int call_count = 0;
    if (++call_count % 50 == 0 || ms > 5.0)
    {
        // std::cout << "[TIME] generate_perehods_with_pairs() took " << ms
        //           << " ms (call #" << call_count << ")\n";
    }
    // std::cout << "[TIME] generate_perehods_with_pairs() took " << ms
    //               << " ms (call #" << call_count << ")\n";
}

// void foldings::make_now_perehods_with_pairs(const std::vector<int> not_now_pairs)
// {
//     // Очищаем списки текущих доступных переходов
//     now_perehody.clear();
//     now_consts.clear();
//     total_rate = 0.0;

//     // Проходим по всем заранее сгенерированным переходам
//     for (const auto& p : perehody)
//     {
//         // Проверяем, не входит ли индекс изменяемой пары в список заблокированных (not_now_pairs)
//         // (not_now_pairs обычно содержит индексы пар, которые под рибосомой или еще не синтезированы)
//         bool is_blocked = false;
        
//         // Быстрый поиск в векторе заблокированных индексов
//         for (int blocked_idx : not_now_pairs) {
//             if (p.target_index == blocked_idx) {
//                 is_blocked = true;
//                 break;
//             }
//         }

//         // Если пара не заблокирована, этот переход возможен прямо сейчас
//         if (!is_blocked)
//         {
//             now_perehody.push_back(p);
//             total_rate += p.constant;
//         }
//     }

//     // Нормализуем константы, чтобы превратить их в вероятности (сумма = 1.0)
//     // Это нужно для функции chooseNextState (рулетки Гиллеспи)
//     if (total_rate > 0.0)
//     {
//         now_consts.reserve(now_perehody.size());
//         for (const auto& p : now_perehody)
//         {
//             now_consts.push_back(p.constant / total_rate);
//         }
//     }
// }

void foldings::make_now_perehods_with_pairs(std::vector<int> not_now_pairs)
{
    now_perehody.clear();
    now_consts.clear();
    total_rate = 0.0;
    //std::vector<bool> exists_buff = exists_pairs;
    //exists_buff[]
    for (int i = 0; i < perehody.size(); ++i)
    {
        bool flag = true;
        std::vector<bool> exists_buff = exists_pairs;
        exists_buff[perehody[i].target_index] = perehody[i].is_forming;
        for(int j = 0; j < not_now_pairs.size(); ++j)
        {
            if((exists_pairs[not_now_pairs[j]] == 1 && perehody[i].target_index != not_now_pairs[j]) || (exists_pairs[not_now_pairs[j]] == 0 && perehody[i].target_index == not_now_pairs[j]))
            {
                flag = false;
            }
        }
        if (flag)
        {
            now_perehody.push_back(perehody[i]);
            now_consts.push_back(perehody[i].constant);
            total_rate += perehody[i].constant;
        }
    }
    // for (int i = 0; i < this->now_perehody.size(); ++i)
    // {
    //     now_consts.push_back(this->now_perehody[i]->constant);
    //     total_rate += this->now_perehody[i]->constant;
    // }
    for (int i = 0; i < this->now_perehody.size(); ++i)
    {
        now_consts[i] /= total_rate;
    }
}