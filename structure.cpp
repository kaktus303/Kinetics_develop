#pragma once
#include "structure.hpp"
#include "globals.hpp"
// ======================== Компараторы ==========================

// Сравнение массивов bool
// struct Comparator_exists {
//     bool operator()(const std::vector<bool>& a, const std::vector<bool>& b) const {
//         for (int i = static_cast<int>(a.size()) - 1; i >= 0; --i) {
//             if (a[i] == b[i]) continue;
//             return b[i]; // если b[i] true, то a < b
//         }
//         return false;
//     }
// };

// // Сравнение векторов (по возрастанию)
// struct Comparator_vector {
//     bool operator()(const std::vector<int>& a, const std::vector<int>& b) const {
//         if (a.size() < b.size()) return true;
//         if (a.size() > b.size()) return false;
//         for (size_t i = 0; i < a.size(); ++i) {
//             if (a[i] != b[i]) return a[i] < b[i];
//         }
//         return false;
//     }
// };

// // Сравнение по времени (по убыванию)
// struct Comparator_time {
//     bool operator()(float a, float b) const {
//         return a > b;
//     }
// };

// // Сравнение по энергии (по возрастанию)
// struct Comparator_energy {
//     bool operator()(float a, float b) const {
//         return a < b;
//     }
// };

// ======================== Класс structure ==========================

// ======================== Конструктор ==========================

structure::structure(std::shared_ptr<heliset> in_heliset, int length,
                     const std::string &ID_val)
    : ID(ID_val)
{
    RNA_length = length;
    heliset1 = in_heliset;
    heliset_size = in_heliset->heliset_size;
    exists.assign(heliset_size, false);

    graph_3.assign(100, std::vector<double>(length, 0.0)); // rna1.graph_seq = 100 (пример)

    helix_rs2.resize(heliset_size);
    for (int i = 0; i < heliset_size; i++)
    {
        auto sh = in_heliset->get(i);
        helix_rs2[i] = sh->D;
    }
}

// ======================== Метод run ==========================

void structure::run()
{
    using namespace std;

    cout << "🧬 Запуск моделирования структуры..." << endl;

    time = 0.0;
    // 1️⃣ Начинаем с того, что нет ни одной спирали
    for (int i = 0; i < heliset_size; ++i)
        exists[i] = false;

    // 2️⃣ Создаём новую структуру foldings
    folding = std::make_shared<foldings>(heliset1, exists);

    std::vector<int> exist_helises;

    // ======================================
    // 🔁 Основной цикл по времени
    while (time < Teta)
    {
        auto it = std::find(foldings_list.begin(), foldings_list.end(), folding);
        if (it != foldings_list.end())
        {
            int index = std::distance(foldings_list.begin(), it); // вычисляем индекс
            std::cout << "Элемент найден, индекс: " << index << "\n";
        }
        else
        {
            std::cout << "Элемента нет\n";
        }
            // 3️⃣ Находим текущий ExistIndex
            // ============================
            // Запоминаем время, когда выросла вся последовательность
            // ============================
            // Выполняем шаг в новое состояние
            double LiveTime = step(time, folding);

            // 4️⃣ Получаем индексы существующих спиралей
            exist_helises = folding.index_exists_true();

            // 5️⃣ Добавляем время в граф для спиралей (Graph 2)
            if (!exist_helises.empty())
                heliset1->add_to_graph(time, LiveTime, exist_helises);

            double time_start = time;
            double time_end = time + LiveTime;
            if (time + LiveTime > Teta)
                time_end = Teta;

            // ==============================================
            // 📊 Заполняем граф последовательностей (Graph 3)

            // 6️⃣ Обновляем время
            time = time_end;

            // 7️⃣ Увеличиваем счётчик перестановок
            GlobalCount++;

            // 👀 Лог текущего состояния
            cout << fixed << setprecision(3)
                 << "t=" << time << " | pos=" << CurPos
                 << " | helises=" << exist_helises.size()
                 << " | LiveTime=" << LiveTime << endl;
        }

        cout << "✅ Симуляция завершена. Время достигло Teta = " << Teta << endl;
    }

    double structure::step(double current_time, foldings f)
    {
        // 🎲 Генератор случайных чисел (один на всю программу)
        static std::random_device rd;
        static std::mt19937 gen(rd());
        static std::uniform_real_distribution<> dist(0.0, 1.0);

        // 🔧 Базовые коэффициенты
        const double k_break_base = 0.1; // базовая скорость распада
        const double k_form_base = k_gr; // скорость образования из конструктора

        // Получаем текущее состояние структуры
        auto exist_helises = folding.index_exists_true();

        // Временные коэффициенты
        std::vector<double> k_form(heliset_size, 0.0);
        std::vector<double> k_break(heliset_size, 0.0);

        // // 1️⃣ вычисляем индивидуальные скорости
        // for (int i = 0; i < heliset_size; ++i)
        // {
        //     auto h = heliset1->get(i);
        //     if (!h) continue;

        //     if (!exists[i])
        //     {
        //         // если спираль не существует — рассчитываем вероятность образования
        //         if (h->length() >= min_stack)
        //             k_form[i] = k_form_base * exp(-h->energy / 1000.0);
        //     }
        //     else
        //     {
        //         // если спираль уже существует — вероятность разрушения
        //         k_break[i] = k_break_base * exp(h->energy / 1000.0);
        //     }
        // }

        // 2️⃣ общая скорость
        double sum_form = std::accumulate(k_form.begin(), k_form.end(), 0.0);
        double sum_break = std::accumulate(k_break.begin(), k_break.end(), 0.0);
        double total_rate = sum_form + sum_break;

        if (total_rate <= 1e-12)
        {
            printf("[INFO] t=%.3f — структура стабилизировалась (total_rate≈0)\n", time);
            time = Teta;
            return 0.0;
        }

        // 3️⃣ выбираем случайный шаг времени
        double r = dist(gen);
        double delta_t = -std::log(r) / total_rate;
        time += delta_t;

        if (time > Teta)
        {
            printf("[INFO] t=%.3f превысило Teta=%.3f — завершение.\n", time, Teta);
            return 0.0;
        }

        // 4️⃣ выбираем случайное событие
        double r2 = dist(gen) * total_rate;
        double cumulative = 0.0;
        int chosen_index = -1;
        bool is_formation = false;

        for (int i = 0; i < heliset_size; ++i)
        {
            cumulative += k_form[i];
            if (r2 < cumulative)
            {
                chosen_index = i;
                is_formation = true;
                break;
            }
            cumulative += k_break[i];
            if (r2 < cumulative)
            {
                chosen_index = i;
                is_formation = false;
                break;
            }
        }

        if (chosen_index == -1)
        {
            printf("[WARN] t=%.3f — событие не выбрано, пропускаем шаг\n", time);
            return delta_t;
        }

        // 5️⃣ применяем событие
        auto target_helix = heliset1->get(chosen_index);
        if (!target_helix)
        {
            printf("[WARN] helix[%d] = nullptr\n", chosen_index);
            return delta_t;
        }

        if (is_formation)
        {
            exists[chosen_index] = true;
            printf("[FORM] t=%.3f | Δt=%.4f | helix=%d formed | E=%.2f kcal/mol\n",
                   time, delta_t, chosen_index, target_helix->energy);
        }
        else
        {
            exists[chosen_index] = false;
            printf("[BREAK] t=%.3f | Δt=%.4f | helix=%d broken | E=%.2f kcal/mol\n",
                   time, delta_t, chosen_index, target_helix->energy);
        }

        // 6️⃣ пересчитываем энергию структуры
        folding = foldings(exists, heliset1);
        folding.energy_calculation();

        printf("[INFO] total_energy = %.3f (loops=%.3f, helixes=%.3f)\n",
               folding.folding_energy, folding.loops_energy, folding.folding_energy - folding.loops_energy);

        return delta_t;
    }

    PerehodResult structure::get_perehod(int exist_index, int curr_pos)
    {
        PerehodResult result{};
        double k = 0.0;
        std::shared_ptr<foldings> next_perehod = nullptr;
        int i_perehoda = -1;

        ArrayRandom array_random; // объект для выбора случайного перехода
        std::vector<double> curr_consts;
        int curr_element = -1;

        // 1️⃣ Если нет ни одной спирали — продолжаем рост
        if (exist_index == -1)
        {
            result.k = k_gr;
            result.next_perehod = nullptr;
            result.curr_pos = curr_pos + 1;
            return result;
        }

        // 2️⃣ Определяем номер структуры, которая может сложиться
        if (rigth_true_perehod[exist_index] != -1)
        {
            curr_element = rigth_true_perehod[exist_index];
        }
        else
        {
            // ищем ближайший элемент не равный -1
            for (int i = exist_index - 1; i >= 0; --i)
            {
                if (rigth_true_perehod[i] != -1)
                {
                    curr_element = rigth_true_perehod[i];
                    break;
                }
            }
        }

        // если структура — максимальная, продолжаем рост
        if (curr_element == -1)
        {
            result.k = k_gr;
            result.next_perehod = nullptr;
            result.curr_pos = curr_pos + 1;
            return result;
        }

        // 3️⃣ Заполняем массив констант
        if (exist_index < heliset_size - 1)
        {
            curr_consts.resize(curr_element + 2, 0.0);
            curr_consts[curr_element + 1] = k_gr; // последняя — константа роста
        }
        else
        {
            curr_consts.resize(perehody.size(), 0.0);
        }

        for (int i = 0; i <= curr_element && i < (int)perehody.size(); ++i)
        {
            curr_consts[i] = perehody[i]->constant;
        }

        // 4️⃣ Суммируем константы
        for (double c : curr_consts)
            k += c;

        // 5️⃣ Выбираем индекс перехода (через Монте-Карло)
        i_perehoda = array_random.draw(curr_consts, k);
        std::cout << "Выбран переход: " << i_perehoda << std::endl;

        if (i_perehoda == -1)
        {
            WriteFile log(rna1->ID + ".log", true);
            log.Writeln("❌ Number of next step doesn't find");
            std::cerr << "❌ Number of next step doesn't find" << std::endl;
        }

        // 6️⃣ Проверяем — рост цепи или реальный переход
        if (i_perehoda == curr_element + 1)
        {
            curr_pos++;
        }
        else if (i_perehoda >= 0 && i_perehoda < (int)perehody.size())
        {
            next_perehod = perehody[i_perehoda]->structure;
        }

        // 7️⃣ Возвращаем результат
        result.k = k;
        result.next_perehod = next_perehod;
        result.curr_pos = curr_pos;

        return result;
    }