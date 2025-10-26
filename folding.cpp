#include "folding.hpp"
#include <cmath>
#include <sstream>
#include <algorithm>

//================= LOOP ==================

loop::loop(int in, const std::vector<int>& out, std::shared_ptr<heliset> input_heliset)
    : input_helix(in), output_helix(out), heliset1(input_heliset) {
    energy_calculation();
}


void loop::sort() {
    std::sort(output_helix.begin(), output_helix.end());
}

//================= FOLDINGS ==================

foldings::foldings(const std::vector<bool>& exists1, std::shared_ptr<heliset> in_heliset)
    : heliset1(in_heliset) {
    heliset_size = heliset1->helices.size();
    perehody.resize(heliset_size);
    outside_const.resize(heliset_size);
    exists = exists1;
    down_loop.resize(heliset_size);
    up_loop.resize(heliset_size);
    loops_add();
}

foldings::foldings(const foldings& f)
    : heliset1(f.heliset1),
      heliset_size(f.heliset_size),
      folding(f.folding),
      exists(f.exists),
      folding_energy(f.folding_energy),
      loops_energy(f.loops_energy) {}

//-----------------------
void foldings::energy_calculation() {
    folding_energy = 0;
    loops_energy = 0;
    if (folding.empty()) return;

    double helix_energy_sum = 0;
    for (auto& l : folding) {
        loops_energy += l->energy;
        auto h = heliset1->get(l->input_helix);
        helix_energy_sum += h->energy;
    }

    // простая модель без перекрытий
    folding_energy = helix_energy_sum + loops_energy;
}

void foldings::loops_add()
{
    // 1️⃣ Очищаем список петель
    folding.clear();

    // Вектор-ключ для поиска в loops_list
    std::vector<int> key;

    // 2️⃣ Инициализируем up_loop и down_loop
    for (int i = 0; i < heliset_size; ++i)
    {
        down_loop[i] = -1;
        up_loop[i] = -1;
    }

    // 3️⃣ Проходим по всем спиралям heliset
    for (int k = 0; k < heliset_size; ++k)
    {
        if (exists[k])
        {
            // Получаем список "верхних" спиралей
            std::vector<int> upper = upper_helix(k);

            // Формируем ключ (копия upper + текущий индекс k)
            key = upper;
            key.push_back(k);

            std::shared_ptr<loop> loop_ptr;

            // Проверяем, есть ли уже такая петля в rna1.loops_list
            auto it = rna1->loops_list.find(key);
            if (it != rna1->loops_list.end())
            {
                // Если есть — используем существующую
                loop_ptr = it->second;
                folding.push_back(loop_ptr);
            }
            else
            {
                // Если нет — создаём новую петлю
                loop_ptr = std::make_shared<Loop>(k, upper, heliset1);
                loop_ptr->output_helix.clear(); // аналог output_helix = null;
                rna1->loops_list[key] = loop_ptr;
                folding.push_back(loop_ptr);
            }

            // 4️⃣ Обновляем связи up_loop и down_loop
            int loop_index = static_cast<int>(folding.size() - 1);

            up_loop[k] = loop_index;

            for (int i = 0; i < static_cast<int>(upper.size()); ++i)
            {
                int k1 = upper[i];
                down_loop[k1] = loop_index;
            }
        }
    }

    // 5️⃣ После добавления всех петель — пересчитываем энергию структуры
    energy_calculation();
}

void foldings::delete_helix(int t) {
    if (t >= 0 && t < (int)exists.size()) exists[t] = false;
}

void foldings::add_helix(int t) {
    if (t >= 0 && t < (int)exists.size()) exists[t] = true;
}

double foldings::if_add_helix(int t) {
    add_helix(t);
    energy_calculation();
    double e = loops_energy;
    delete_helix(t);
    return e;
}

std::string foldings::bracket_dots(int sequence_length) {
    std::string res(sequence_length, '.');
    auto exists_idx = index_exists_true();
    for (int i : exists_idx) {
        auto h = heliset1->get(i);
        for (int j = h->A; j <= h->B; ++j) res[j] = '(';
        for (int j = h->C; j <= h->D; ++j) res[j] = ')';
    }
    return res;
}

std::vector<int> foldings::index_exists_true() {
    std::vector<int> idx;
    for (int i = 0; i < (int)exists.size(); ++i)
        if (exists[i]) idx.push_back(i);
    return idx;
}
