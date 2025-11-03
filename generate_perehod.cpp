#include "folding.hpp"
#include "perehod.hpp"
#include "constants.h"
#include <memory>
#include <vector>
#include <cstdio>

std::vector<perehod> foldings::generate_perehods()
{
    std::vector<perehod> result;

    // 2️⃣ Попробуем образовать новые спирали
    for (int i = 0; i < heliset_size; i++)
    {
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

            // Создаем новую структуру
            auto next_state = std::make_shared<foldings>(*this);
            next_state->add_helix(i);

            // Константа перехода (энергия образования)
            double k = h->energy;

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
            double k = fabs(heliset1->get(i)->energy);

            perehod ph(next_state, k);
            result.push_back(ph);
        }
    }

    return result;
}
