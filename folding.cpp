
#include <vector>
#include <string>
#include <sstream>
#include <iostream>
#include <iomanip>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include "folding.hpp"
// ---------------------------
// Заглушки / интерфейсы (TODO)
// ---------------------------
//
// Эти структуры — минимальные "подстановки", которые использует перевод.
// Замените их реальными классами/структурами из вашего проекта.
//
// Комментарии:
// - В Java коде использовались поля A,B,C,D,energy у helix.
// - heliset должен уметь возвращать helix* по индексу и содержать:
//     - int heliset_size
//     - std::vector<std::vector<int>> Compatible (матрица совместимости)
// - Глобальный rna1 содержит таблицы energy_loops_coef и др.
// - При переносе алгоритма убедитесь, что совпадают индексы и единицы измерения.

struct helix {
    int A; // левый край
    int B; // внутренний предел
    int C; // ...
    int D; // правый край
    double energy;
    // В Java мог быть и другой набор полей; поправьте при необходимости.
};

struct heliset {
    int heliset_size = 0;
    std::vector<helix*> hel; // hel[i] — указатель на helix
    // Compatible[i][j] >= 0 означает совместимость (в Java использовалось)
    std::vector<std::vector<int>> Compatible;

    helix* get(int idx) const {
        if (idx < 0 || idx >= (int)hel.size()) return nullptr;
        return hel[idx];
    }
};

// Простейший глобальный контейнер для параметров (замена rna1.* в Java)
namespace rna1 {
    // Пример: коэффициенты для петлей (см. Java: energy_loops_coef)
    // Заполните корректными значениями из вашего проекта.
    inline std::vector<double> energy_loops_coef = std::vector<double>(50, 1.0);
    // Другие глобальные параметры можно добавить сюда.
}

// ---------------------------
// Перевод класса loop
// ---------------------------
//
// Java: public class loop { int input_helix; Vector output_helix; double energy; ... }
// C++: класс loop, использует std::vector<int> вместо Vector.

class loop {
public:
    int input_helix;                // индекс входящей спирали (как в Java)
    std::vector<int> output_helix;  // индексы исходящих спиралей
    double energy;                  // энергия петли (кал/моль в Java коде умножал на 1000)
    heliset* heliset1;              // указатель на набор спиралей (как в Java)

    // Конструктор (в Java: loop(int t, Vector upper, heliset h))
    loop(int in_helix = -1, const std::vector<int>& upper = {}, heliset* hset = nullptr)
        : input_helix(in_helix), output_helix(upper), energy(0.0), heliset1(hset)
    {
        energy_calculation();
    }

    // Копирующий конструктор и оператор присваивания оставляем дефолтными.
    // В Java использовался метод sort(), который мы также реализуем.

    // Расчёт энергии петли.
    // Здесь мы постарались перенести логику, присутствующую в Java-файле.
    // В оригинале логика зависит от `loop_length` и из rna1.energy_loops_coef.
    void energy_calculation() {
        energy = 0.0;
        if (!heliset1) return;

        helix* in_h = heliset1->get(input_helix);
        if (!in_h) return;

        // определим границы петли по входящей спирали
        int left = in_h->A;
        int right = in_h->D;

        // рассчитываем длину петли: суммарное расстояние между концами входящей и всех выходящих
        // (в Java логика более сложная; здесь — приближение, сохраните вашу оригинальную формулу)
        int loop_length = 0;
        if (output_helix.empty()) {
            // свободная петля: длина = расстояние внутри входящей
            loop_length = right - left - 1;
        } else {
            // найти min A и max D среди output_helix
            int minA = INT32_MAX, maxD = INT32_MIN;
            for (int idx : output_helix) {
                helix* h = heliset1->get(idx);
                if (!h) continue;
                if (h->A < minA) minA = h->A;
                if (h->D > maxD) maxD = h->D;
            }
            if (minA == INT32_MAX || maxD == INT32_MIN) {
                loop_length = right - left - 1;
            } else {
                // длина петли приблизительно между внутренними границами
                loop_length = (minA - left - 1) + (right - maxD - 1);
                if (loop_length < 0) loop_length = right - left - 1;
            }
        }

        // Далее — выбрать энергию в зависимости от длины петли.
        // Я перенёс ту же логику, что видел в Java: разные диапазоны длины -> разные индексы energy_loops_coef.
        // Возможно в вашем проекте есть точная таблица — подставьте её.
        double base = 0.0;
        if (loop_length <= 1) base = rna1::energy_loops_coef[0];
        else if (loop_length == 2) base = rna1::energy_loops_coef[1];
        else if (loop_length == 3) base = rna1::energy_loops_coef[2];
        else if (loop_length == 4) base = rna1::energy_loops_coef[3];
        else if (loop_length == 5) base = rna1::energy_loops_coef[4];
        else if (loop_length >= 6 && loop_length <= 10) base = rna1::energy_loops_coef[5];
        else if (loop_length >= 11 && loop_length <= 20) base = rna1::energy_loops_coef[6];
        else if (loop_length >= 21 && loop_length <= 29) base = rna1::energy_loops_coef[7];
        else base = rna1::energy_loops_coef[8];

        // В Java часто умножали на 3.0..3.7 и затем на 1000 - здесь оставим типичное умножение:
        energy = base * 1000.0;
    }

    // Сортировка выходных спиралей (по индексу)
    void sort_output() {
        std::sort(output_helix.begin(), output_helix.end());
    }

    // Отладочный вывод (замена java toString / print)
    std::string to_string() const {
        std::ostringstream ss;
        ss << "Loop(input=" << input_helix << ", outputs=[";
        for (size_t i = 0; i < output_helix.size(); ++i) {
            if (i) ss << ",";
            ss << output_helix[i];
        }
        ss << "], energy=" << energy << ")";
        return ss.str();
    }
};

// ---------------------------
// Перевод класса foldings
// ---------------------------
//
// Java: public class foldings { Vector perehody; Vector folding; boolean checked; ... }
// C++: класс foldings с методами loops_add, energy_calculation, upper_helix и др.

class foldings {
public:
    // Конструктор принимает массив булей exists (true = спираль присутствует)
    // и указатель на heliset.
    foldings(const std::vector<bool>& exists_in, heliset* hset)
        : exists(exists_in), heliset1(hset)
    {
        heliset_size = (heliset1 ? heliset1->heliset_size : 0);
        perehody.resize(heliset_size);
        outside_const.resize(heliset_size, 0.0);
        down_loop.assign(heliset_size, -1);
        up_loop.assign(heliset_size, -1);
        loops_add();
        checked = false;
    }

    // Копирующий конструктор
    foldings(const foldings& other) = default;

    // Добавить спираль (включение)
    void add_helix(int t) {
        if (t >= 0 && t < (int)exists.size()) {
            exists[t] = true;
            loops_add();
        }
    }

    // Удалить спираль (выключение)
    void delete_helix(int t) {
        if (t >= 0 && t < (int)exists.size()) {
            exists[t] = false;
            loops_add();
        }
    }

    // Пересчитать все петли (воссоздать folding vector)
    void loops_add() {
        folding.clear();
        std::fill(down_loop.begin(), down_loop.end(), -1);
        std::fill(up_loop.begin(), up_loop.end(), -1);

        for (int t = 0; t < heliset_size; ++t) {
            if (!exists[t]) continue;
            std::vector<int> upper = upper_helix(t);
            loop lp(t, upper, heliset1);
            folding.push_back(lp);
            int loop_index = (int)folding.size() - 1;
            up_loop[t] = loop_index;
            for (int idx : upper) {
                if (idx >= 0 && idx < (int)down_loop.size())
                    down_loop[idx] = loop_index;
            }
        }
        energy_calculation();
    }

    // Рассчитать энергию всей укладки (folding_energy) и сумму энергий петель (loops_energy)
    void energy_calculation() {
        folding_energy = 0.0;
        loops_energy = 0.0;
        double helises_energy = 0.0;

        for (auto& lp : folding) {
            loops_energy += lp.energy;
            helix* h = heliset1 ? heliset1->get(lp.input_helix) : nullptr;
            if (h) helises_energy += h->energy;
        }
        // В Java часть логики могла учитывать пересечения splices/compatibility.
        // Здесь применяем простую сумму:
        folding_energy = loops_energy + helises_energy;
    }

    // Получить перечень "верхних" спиралей для спирали t (подобно Java: upper_helix)
    std::vector<int> upper_helix(int t) {
        std::vector<int> upper;
        if (!heliset1) return upper;
        helix* sh_t = heliset1->get(t);
        if (!sh_t) return upper;

        int l = sh_t->A;
        int r = sh_t->D;

        // в Java цикл шел от heliset_size-1 до 0
        for (int i = heliset_size - 1; i >= 0; --i) {
            if (!exists[i]) continue;
            // Compatible имеет значение >=0 если совместимы
            if (i < (int)heliset1->Compatible.size() && t < (int)heliset1->Compatible.size()) {
                if (heliset1->Compatible[t][i] >= 0) {
                    helix* sh_i = heliset1->get(i);
                    if (!sh_i) continue;
                    // Условие "sh_i.A > l && sh_i.D < r" — вложенность
                    if (sh_i->A > l && sh_i->D < r) {
                        upper.push_back(i);
                        // обновляем r, как в Java: r = sh_i.B
                        r = sh_i->B;
                    }
                }
            }
        }
        return upper;
    }

    // Проверка на "клевер" (clover_check) — как в Java,
    // возвращает true если ровно 4 существующие спирали и их границы соответствуют условию.
    bool clover_check() const {
        std::vector<int> idx = index_exists_true();
        if (idx.size() == 4) {
            helix* h1 = heliset1->get(idx[0]);
            helix* h2 = heliset1->get(idx[1]);
            helix* h3 = heliset1->get(idx[2]);
            helix* h4 = heliset1->get(idx[3]);
            if (!h1 || !h2 || !h3 || !h4) return false;
            return (h4->A < h1->A && h1->C < h2->A && h2->C < h3->A && h3->C < h4->D);
        }
        return false;
    }

    // Получить индексы спиралей, которые сейчас включены (exists == true)
    std::vector<int> index_exists_true() const {
        std::vector<int> res;
        for (int i = 0; i < (int)exists.size(); ++i) {
            if (exists[i]) res.push_back(i);
        }
        return res;
    }

    // Отладочный вывод всего состояния foldings
    std::string to_string() const {
        std::ostringstream ss;
        ss << "foldings: heliset_size=" << heliset_size << ", folding.size=" << folding.size()
           << ", folding_energy=" << folding_energy << ", loops_energy=" << loops_energy << "\n";
        for (size_t i = 0; i < folding.size(); ++i) {
            ss << "  loop[" << i << "] = " << folding[i].to_string() << "\n";
        }
        return ss.str();
    }
}