// Генерация переходов и фильтрация по текущим ограничениям цепи.
#include "perehod.hpp"
#include "globals.hpp"
#include <memory>
#include <vector>
#include <iostream>
#include <cmath>
#include <chrono>

// ============================================================================
// Энергия состояния детерминированно зависит ТОЛЬКО от маски пар
// (heliset/pairset и конфигурация фиксированы на протяжении запуска),
// поэтому энергии кэшируются глобально (globals.cpp: energy_cache_shared).
// Кэш общий для всех потоков, всех M прогонов и всех состояний — повторные обращения
// используют ранее вычисленное значение, если оно уже записано.
// Промах: тяжёлый foldings строится БЕЗ удержания блокировки сегмента;
// гонка двух потоков на одну маску безвредна (значение детерминировано,
// emplace оставит одну запись).
// ВНИМАНИЕ: кэш валиден, пока в процессе используется один heliset/pairset
// для моделирования (сейчас это так: симуляция идёт только на одном наборе спиралей).
// ============================================================================

/// Получает энергию маски пар из общего кэша или рассчитывает её при промахе.
static double get_state_energy(const std::vector<bool> &mask, std::shared_ptr<heliset> hs, std::shared_ptr<pairset> ps)
{
    const StateKey &key_ref = make_state_key_tl(mask);
    double e;
    if (energy_cache_shared.find(key_ref, e))
        return e;

    // Промах — вычисляем вне блокировки (дорогая операция). Конструктор
    // foldings сам по себе make_state_key_tl не вызывает (рекурсии нет:
    // generate_perehods у temp_state не вызывается), но копия дешевле страховки.
    StateKey key = key_ref;
    foldings temp_state(mask, hs, ps);
    e = temp_state.folding_energy;
    energy_cache_shared.insert(key, e);
    return e;
}

/// Перечисляет допустимые образования и разрушения пар и вычисляет скорости.
void foldings::generate_perehods_with_pairs()
{
    last_blocked_pairs.reset();
    ribosome_rate.reset();
    active_transitions.clear();
    total_rate = 0.0;
    perehody.clear();
    now_consts.clear();

    // Одна рабочая копия маски: включаем/выключаем в ней бит кандидата,
    // вместо копирования всего вектора на каждый переход.
    std::vector<bool> new_exists = exists_pairs;

    // ------------------- Образование новых пар -------------------
    for (int i = 0; i < pairset1->pairset_size; ++i)
    {
        if (exists_pairs[i])
            continue;

        // Проверяем совместимость с уже существующими парами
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

        bool neibour = false;
        for (int j : pairset1->potentialy_neibors[i])
        {
            if (exists_pairs[j])
            {
                neibour = true;
                break;
            }
        }

        double k;
        if (neibour)
        {
            // Зипpering: соседняя пара уже есть — энергия не нужна вовсе
            k = k0;
        }
        else
        {
            new_exists[i] = true;
            double e_new = get_state_energy(new_exists, heliset1, pairset1);
            new_exists[i] = false;
            k = k0 * exp((folding_energy - e_new) / RT);
        }
        perehody.emplace_back(i, true, k);
    }

    // ------------------- Разрушение существующих пар -------------------
    for (int i = 0; i < pairset1->pairset_size; ++i)
    {
        if (!exists_pairs[i])
            continue;

        int neibour = 0;
        for (int j : pairset1->potentialy_neibors[i])
        {
            if (exists_pairs[j])
                ++neibour;
        }
        if (neibour >= 2)
            continue; // пара внутри стека — не разрушается с краю

        double k;
        if (neibour == 1)
        {
            new_exists[i] = false;
            double e_new = get_state_energy(new_exists, heliset1, pairset1);
            new_exists[i] = true;
            k = k0 * exp((folding_energy - e_new) / RT);
        }
        else
        {
            k = k0;
        }
        perehody.emplace_back(i, false, k);
    }
}

/// Отбирает доступные сейчас события и нормирует их вероятности.
void foldings::make_now_perehods_with_pairs(const std::vector<int> &not_now_pairs)
{
    if (last_blocked_pairs && *last_blocked_pairs == not_now_pairs)
        return;

    active_transitions.clear();
    now_consts.clear();
    total_rate = 0.0;

    const int P = static_cast<int>(exists_pairs.size());

    // Битовая маска заблокированных пар вместо O(P*B) проверок с копиями.
    // Буфер переиспользуемый thread_local — функция вызывается на каждом
    // шаге Гиллеспи, аллокация здесь была бы миллиардной за прогон.
    static thread_local std::vector<char> blocked;
    blocked.assign(P, 0);
    for (int idx : not_now_pairs)
    {
        if (idx >= 0 && idx < P)
            blocked[idx] = 1;
    }

    // Инвариант модели: текущее состояние не содержит заблокированных пар
    // (переходы в такие состояния отфильтровываются). Если он выполнен, то
    //  - переход "образование i" запрещён <=> пара i заблокирована;
    //  - переход "разрушение i" разрешён всегда.
    bool current_is_clean = true;
    for (int idx : not_now_pairs)
    {
        if (idx >= 0 && idx < P && exists_pairs[idx])
        {
            current_is_clean = false;
            break;
        }
    }

    if (current_is_clean)
    {
        for (std::size_t i = 0; i < perehody.size(); ++i)
        {
            const auto &p = perehody[i];
            if (p.is_forming && blocked[p.target_index])
                continue;
            active_transitions.push_back(i);
            total_rate += p.constant;
        }
    }
    else
    {
        // Консервативный fallback: старая семантика (проверка маски целиком)
        for (std::size_t i = 0; i < perehody.size(); ++i)
        {
            const auto &p = perehody[i];
            std::vector<bool> exists_buff = exists_pairs;
            exists_buff[p.target_index] = p.is_forming;
            bool flag = true;
            for (int idx : not_now_pairs)
            {
                if (idx >= 0 && idx < P && exists_buff[idx])
                {
                    flag = false;
                    break;
                }
            }
            if (flag)
            {
                active_transitions.push_back(i);
                total_rate += p.constant;
            }
        }
    }

    // Защита от деления на ноль (тупиковое состояние: переходов нет)
    if (total_rate > 0.0)
    {
        now_consts.reserve(active_transitions.size());
        for (std::size_t i : active_transitions)
            now_consts.push_back(perehody[i].constant / total_rate);
    }
    last_blocked_pairs = not_now_pairs;
}
