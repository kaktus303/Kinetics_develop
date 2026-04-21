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
    //total_rate = 0.0;
    //  Генерация новых спиралей
    // std::cout << "Start Generating " << pairset1->pairset_size << "\n";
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

            auto next_state = std::make_shared<foldings>(new_exists, heliset1, pairset1);
            // Константа перехода (энергия образования)
            if (neibour == 1)
            {
                // std::cout << "Zashly v sosedey\n";
                k = k0;
            }
            else
            {
                k = k0 *
                    exp((folding_energy - next_state->folding_energy) / RT);
            } // std::cout << "Created helix " << i << " formation, energy: " << k << "\n";

            // Сразу создаём shared_ptr
            perehody.push_back(std::make_shared<perehod>(next_state, k));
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

            auto next_state = std::make_shared<foldings>(new_exists, heliset1, pairset1);
            if (neibour == 1)
            {
                k = k0 *
                    exp((folding_energy - next_state->folding_energy) / RT);
                // std::cout << "K = " << ((folding_energy - loops_energy) - (next_state->folding_energy - next_state->loops_energy)) << "\n";
            }
            else
            {
                k = k0;
            }
            // Константа расплетания — абсолютная величина энергии

            // std::cout << "Konst =  " << (folding_energy-loops_energy) - (next_state->folding_energy - next_state->loops_energy) / RT << '\n';
            perehody.push_back(std::make_shared<perehod>(next_state, k));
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
void foldings::generate_perehods()
{
    // std::cout << "go go go\n";
    //  Очистим старые переходы
    perehody.clear();

    std::vector<bool> new_exists;
    now_consts.clear();
    total_rate = 0.0;
    //  Генерация новых спиралей
    for (int i = 0; i < heliset_size; ++i)
    {
        if (!exists[i])
        {
            // Проверяем совместимость с уже существующими спиралями
            bool allow = true;
            for (int j = 0; j < heliset_size; ++j)
            {
                if (exists[j] && heliset1->Compatible[i][j] == -1)
                {
                    allow = false;
                    break;
                }
            }

            if (!allow)
                continue;

            // Создаём новую конфигурацию с добавленной спиралью
            new_exists = exists;
            new_exists[i] = true;

            auto next_state = std::make_shared<foldings>(new_exists, heliset1);

            // Константа перехода (энергия образования)
            double k = k0 *
                       exp((loops_energy - next_state->loops_energy) / RT);

            // std::cout << "Created helix " << i << " formation, energy: " << k << "\n";

            // Сразу создаём shared_ptr
            perehody.push_back(std::make_shared<perehod>(next_state, k));
        }
    }

    //  Разрушение существующих спиралей
    for (int i = 0; i < heliset_size; ++i)
    {
        if (exists[i])
        {
            // std::cout << "Destroying helix " << i << "\n";

            new_exists = exists;
            new_exists[i] = false;

            auto next_state = std::make_shared<foldings>(new_exists, heliset1);

            // Константа расплетания — абсолютная величина энергии
            double k = k0 *
                       exp((heliset1->get(i)->energy) / RT);

            perehody.push_back(std::make_shared<perehod>(next_state, k));
        }
    }

    //  std::cout << "Total transitions generated: " << perehody.size() << "\n";
}
void foldings::make_now_perehods(std::vector<int> not_now_helices)
{
    now_perehody.clear();
    now_consts.clear();
    total_rate = 0.0;
    for (int i = 0; i < perehody.size(); ++i)
    {
        if (perehody[i]->structure->can_be_now(not_now_helices))
        {
            now_perehody.push_back(perehody[i]);
        }
    }
    for (int i = 0; i < this->now_perehody.size(); ++i)
    {
        now_consts.push_back(this->now_perehody[i]->constant);
        total_rate += this->now_perehody[i]->constant;
    }
    for (int i = 0; i < this->now_perehody.size(); ++i)
    {
        now_consts[i] /= total_rate;
    }
}
void foldings::make_now_perehods_with_pairs(std::vector<int> not_now_pairs)
{
    now_perehody.clear();
    now_consts.clear();
    total_rate = 0.0;
    for (int i = 0; i < perehody.size(); ++i)
    {
        if (perehody[i]->structure->can_be_now_pairs(not_now_pairs))
        {
            now_perehody.push_back(perehody[i]);
        }
    }
    for (int i = 0; i < this->now_perehody.size(); ++i)
    {
        now_consts.push_back(this->now_perehody[i]->constant);
        total_rate += this->now_perehody[i]->constant;
    }
    for (int i = 0; i < this->now_perehody.size(); ++i)
    {
        now_consts[i] /= total_rate;
    }
}