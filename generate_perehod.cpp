#include "perehod.hpp"
#include <memory>
#include <vector>
#include <iostream>
#include <cmath>
void foldings::generate_perehods_with_pairs()
{
    // std::cout << "go go go\n";
    //  Очистим старые переходы
    perehody.clear();

    std::vector<bool> new_exists;
    double k;
    now_consts.clear();
    total_rate = 0.0;
    //  Генерация новых спиралей
    for (int i = 0; i < pairset1->pairset_size; ++i)
    {
        bool neibour = 0;
        if (!exists[i])
        {
            // Проверяем совместимость с уже существующими спиралями
            bool allow = true;
            for (int j = 0; j < pairset1->pairset_size; ++j)
            {
                if (exists[j] && pairset1->Compatible[i][j] == 0)
                {
                    allow = false;
                    for(int p = 0; p < pairset1->potentialy_neibors[i].size(); ++p)
                    {
                        if(pairset1->potentialy_neibors[j][p] == i) neibour = 1;
                    }
                    break;
                }

            }

            if (!allow)
                continue;

            // Создаём новую конфигурацию с добавленной спиралью
            new_exists = exists;
            new_exists[i] = true;

            auto next_state = std::make_shared<foldings>(new_exists, heliset1, pairset1);
            // Константа перехода (энергия образования)
            if(neibour == 1)
            {
                k = k0;
            }
            else
            {
                k = k0 * (heliset1->get(i)->length() - 1) *
                       exp((loops_energy - next_state->loops_energy) / RT);
            }        // std::cout << "Created helix " << i << " formation, energy: " << k << "\n";

            // Сразу создаём shared_ptr
            perehody.push_back(std::make_shared<perehod>(next_state, k));
        }
    }

    //  Разрушение существующих спиралей
    for (int i = 0; i < heliset_size; ++i)
    {
        bool neibour = 0;
        if (exists[i])
        {
            // std::cout << "Destroying helix " << i << "\n";
            for(int j = 0; j < pairset1->potentialy_neibors[i].size(); ++j)
            {   
                if(exists[pairset1->potentialy_neibors[i][j]] == 1)
                {
                    neibour = 1;
                }
            }

            new_exists = exists;
            new_exists[i] = false;

            auto next_state = std::make_shared<foldings>(new_exists, heliset1);
            if(neibour == 1)
            {
                k = k0 * (heliset1->get(i)->length() - 1) *
                       exp((heliset1->get(i)->energy) / RT); 
            }
            else 
            {
                //=======Неверно доработай, Не указанно в файлах Титова=====
                k = k0 * (heliset1->get(i)->length() - 1) *
                       exp((heliset1->get(i)->energy) / RT);
            }
            // Константа расплетания — абсолютная величина энергии
            k = k0 * (heliset1->get(i)->length() - 1) *
                       exp((heliset1->get(i)->energy) / RT);

            perehody.push_back(std::make_shared<perehod>(next_state, k));
        }
    }

    //  std::cout << "Total transitions generated: " << perehody.size() << "\n";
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
            double k = k0 * (heliset1->get(i)->length() - 1) *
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
            double k = k0 * (heliset1->get(i)->length() - 1) *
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