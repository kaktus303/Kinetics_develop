#pragma once
#include "structure.hpp"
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
              double k_gr_val, double Teta_val, int min_stack_val, const std::string& ID_val)
        : k_gr(k_gr_val), Teta(Teta_val), min_stack(min_stack_val), ID(ID_val)
    {
        RNA_length = length;
        heliset1 = in_heliset;
        heliset_size = in_heliset->heliset_size;
        exists.assign(heliset_size, false);

        graph_3.assign(100, std::vector<double>(length, 0.0)); // rna1.graph_seq = 100 (пример)

        helix_rs2.resize(heliset_size);
        for (int i = 0; i < heliset_size; i++) {
            auto sh = in_heliset->get(i);
            helix_rs2[i] = sh->D;
        }
    }

    // ======================== Метод run ==========================

    void structure::run(const groups_list& groups_list1)
{
    using namespace std;

    cout << "🧬 Запуск моделирования структуры..." << endl;

    time = 0.0;
    CurPos = 0;
    ExistIndex = -1;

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
        // 3️⃣ Находим текущий ExistIndex
        for (int i = ExistIndex + 1; i < heliset_size; ++i)
        {
            if (helix_rs2[i] <= CurPos)
            {
                ExistIndex = i;
                auto helix1 = heliset1->get(i);
                if (helix1->grown_time == 0.0)
                    helix1->grown_time = time;
            }
        }

        // ============================
        // Запоминаем время, когда выросла вся последовательность
        if (CurPos == RNA_length - 1 && rna1->grown_time == 0.0)
            rna1->grown_time = time;

        // ============================
        // Выполняем шаг в новое состояние
        double LiveTime = step(time, groups_list1);

        // 4️⃣ Получаем индексы существующих спиралей
        exist_helises = folding->index_exists_true();

        // 5️⃣ Добавляем время в граф для спиралей (Graph 2)
        if (!exist_helises.empty())
            heliset1->add_to_graph(time, LiveTime, exist_helises);

        double time_start = time;
        double time_end = time + LiveTime;
        if (time + LiveTime > Teta)
            time_end = Teta;

        // ==============================================
        // 📊 Заполняем граф последовательностей (Graph 3)
        if (!exist_helises.empty())
        {
            int n_start = static_cast<int>((rna1->graph_seq * time_start) / Teta);
            int n_end = static_cast<int>((rna1->graph_seq * time_end) / Teta);

            for (int i = n_start; i <= n_end; ++i)
            {
                double next_time = 0.0;
                if (i + 1 < rna1->graph_seq)
                {
                    next_time = ((i + 1) * Teta) / rna1->graph_seq;
                }
                else
                {
                    // если конец превышает Teta
                    for (int idx : exist_helises)
                    {
                        auto helix1 = heliset1->get(idx);
                        for (int k = helix1->A; k <= helix1->B; ++k)
                            graph_3[rna1->graph_seq - 1][k] +=
                                (time_end > Teta ? (Teta - time_start) : (time_end - time_start));

                        for (int k = helix1->C; k <= helix1->D; ++k)
                            graph_3[rna1->graph_seq - 1][k] +=
                                (time_end > Teta ? (Teta - time_start) : (time_end - time_start));
                    }
                    break;
                }

                // если конец жизни попадает в текущий интервал
                if (next_time > time_end)
                {
                    for (int idx : exist_helises)
                    {
                        auto helix1 = heliset1->get(idx);
                        for (int k = helix1->A; k <= helix1->B; ++k)
                            graph_3[i][k] += (time_end - time_start);
                        for (int k = helix1->C; k <= helix1->D; ++k)
                            graph_3[i][k] += (time_end - time_start);
                    }
                }
                else
                {
                    // конец жизни лежит дальше
                    for (int idx : exist_helises)
                    {
                        auto helix1 = heliset1->get(idx);
                        for (int k = helix1->A; k <= helix1->B; ++k)
                            graph_3[i][k] += (next_time - time_start);
                        for (int k = helix1->C; k <= helix1->D; ++k)
                            graph_3[i][k] += (next_time - time_start);
                    }
                    time_start = next_time;
                }
            }
        }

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


    // ======================== Вспомогательные методы ==========================

    void structure::update_graph3(double LiveTime, const std::vector<int>& exist_helises) {
        if (exist_helises.empty()) return;

        double time_start = time;
        double time_end = time + LiveTime;
        if (time_end > Teta) time_end = Teta;

        int graph_seq = static_cast<int>(graph_3.size());
        int n_start = static_cast<int>((graph_seq * time_start) / Teta);
        int n_end = static_cast<int>((graph_seq * time_end) / Teta);

        for (int i = n_start; i <= n_end; ++i) {
            double next_time = (i + 1 < graph_seq)
                ? ((i + 1) * Teta) / graph_seq
                : Teta;

            for (int idx : exist_helises) {
                auto helix1 = heliset1->get(idx);
                for (int k = helix1->A; k <= helix1->B; ++k)
                    graph_3[i][k] += (std::min(next_time, time_end) - time_start);
                for (int k = helix1->C; k <= helix1->D; ++k)
                    graph_3[i][k] += (std::min(next_time, time_end) - time_start);
            }
        }
    }
double structure::step(double current_time)
{
    // 🎲 Генератор случайных чисел (один на всю программу)
    static std::random_device rd;
    static std::mt19937 gen(rd());
    static std::uniform_real_distribution<> dist(0.0, 1.0);

    // 🔧 Базовые коэффициенты
    const double k_break_base = 0.1; // базовая скорость распада
    const double k_form_base = k_gr;  // скорость образования из конструктора

    // Получаем текущее состояние структуры
    auto exist_helises = folding.index_exists_true();

    // Временные коэффициенты
    std::vector<double> k_form(heliset_size, 0.0);
    std::vector<double> k_break(heliset_size, 0.0);

    // 1️⃣ вычисляем индивидуальные скорости
    for (int i = 0; i < heliset_size; ++i)
    {
        auto h = heliset1->get(i);
        if (!h) continue;

        if (!exists[i])
        {
            // если спираль не существует — рассчитываем вероятность образования
            if (h->length() >= min_stack)
                k_form[i] = k_form_base * exp(-h->energy / 1000.0);
        }
        else
        {
            // если спираль уже существует — вероятность разрушения
            k_break[i] = k_break_base * exp(h->energy / 1000.0);
        }
    }

    // 2️⃣ общая скорость
    double sum_form = std::accumulate(k_form.begin(), k_form.end(), 0.0);
    double sum_break = std::accumulate(k_break.begin(), k_break.end(), 0.0);
    double total_rate = sum_form + sum_break;

    if (total_rate <= 1e-12) {
        printf("[INFO] t=%.3f — структура стабилизировалась (total_rate≈0)\n", time);
        time = Teta;
        return 0.0;
    }

    // 3️⃣ выбираем случайный шаг времени
    double r = dist(gen);
    double delta_t = -std::log(r) / total_rate;
    time += delta_t;

    if (time > Teta) {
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
        if (r2 < cumulative) {
            chosen_index = i;
            is_formation = true;
            break;
        }
        cumulative += k_break[i];
        if (r2 < cumulative) {
            chosen_index = i;
            is_formation = false;
            break;
        }
    }

    if (chosen_index == -1) {
        printf("[WARN] t=%.3f — событие не выбрано, пропускаем шаг\n", time);
        return delta_t;
    }

    // 5️⃣ применяем событие
    auto target_helix = heliset1->get(chosen_index);
    if (!target_helix) {
        printf("[WARN] helix[%d] = nullptr\n", chosen_index);
        return delta_t;
    }

    if (is_formation) {
        exists[chosen_index] = true;
        printf("[FORM] t=%.3f | Δt=%.4f | helix=%d formed | E=%.2f kcal/mol\n",
               time, delta_t, chosen_index, target_helix->energy);
    } else {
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