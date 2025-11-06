#include "perehod.hpp"
#include <memory>
#include <vector>
#include <cstdio>

std::vector<perehod> foldings::generate_perehods()
{
    std::vector<perehod> result;
    std::vector<bool> new_exists = exists;
    // 2️⃣ Попробуем образовать новые спирали
    for (int i = 0; i < heliset_size; i++)
    {
        new_exists = exists;
        if (!exists[i]) // спираль ещё не образована
        {
            auto h = heliset1->get(i);

            // Проверяем: можно ли образовать
            bool allow = true;

            for (int j = 0; j < heliset_size; j++)
            {
                if (exists[j])
                {
                    int c = heliset1->Compatible[i][j];

                    if (c == -1) // несовместимо
                    {
                        allow = false;
                        break;
                    }
                }
            }

            if (!allow)
                continue;

            new_exists[i] = true;
            // Создаем новую структуру
            auto next_state = std::make_shared<foldings>(new_exists, heliset1);
            // next_state->add_helix(i);
            // next_state->exists[i] = 1;

            // Константа перехода (энергия образования)
            double k = k0 * (heliset1->get(i)->length()-1) * exp((loops_energy -
                                        next_state->loops_energy)/RT);
            std::cout << "||||" << exp(-(loops_energy -
                                        next_state->loops_energy)/RT) << "||||\n";

            perehod ph(next_state, k);
            result.push_back(ph);
        }
    }

    // 3️⃣ Попробуем разрушить уже существующие спирали
    for (int i = 0; i < heliset_size; i++)
    {
        if (exists[i])
        {
            auto next_state = std::make_shared<foldings>(*this);

            // удаляем спираль
            next_state->exists[i] = false;

            // константа расплетания — абсолютная величина энергии
            double k = k0 * (heliset1->get(i)->length()-1) * exp((heliset1->get(i)->energy)/RT);

            perehod ph(next_state, k);
            result.push_back(ph);
        }
    }

    return result;
}
