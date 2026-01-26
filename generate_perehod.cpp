#include "perehod.hpp"
#include <memory>
#include <vector>
#include <iostream>
#include <cmath>

void foldings::generate_perehods(int cur_pos)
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
        if (!exists[i] && heliset1->get(i)->check_helix(cur_pos))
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
    for (int i = 0; i < this->perehody.size(); ++i)
    {
        now_consts.push_back(this->perehody[i]->constant);
        total_rate += this->perehody[i]->constant;
    }
    for (int i = 0; i < this->perehody.size(); ++i)
    {
        now_consts[i] /= total_rate;
    }

    //  std::cout << "Total transitions generated: " << perehody.size() << "\n";
}
