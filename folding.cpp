#include "folding.hpp"
#include <cmath>
#include <sstream>
#include <algorithm>

//================= LOOP ==================

loop::loop(int in, const std::vector<int>& out, std::shared_ptr<heliset> input_heliset)
    : input_helix(in), output_helix(out), heliset1(input_heliset) {
    energy_calculation();
}

void loop::energy_calculation() {
    auto in_helix = heliset1->get(input_helix);
    int loop_length = 0;

    switch (output_helix.size()) {
        case 0: { // hairpin
            loop_length = in_helix->C - in_helix->B - 1;
            hairpin_energy(loop_length);
            break;
        }
        case 1: { // internal or bulge loop
            int out_index = output_helix[0];
            auto out_helix = heliset1->get(out_index);
            int l_loop = out_helix->A - in_helix->B - 1;
            int r_loop = in_helix->C - out_helix->D - 1;
            l_loop = std::max(l_loop, 0);
            r_loop = std::max(r_loop, 0);
            loop_length = l_loop + r_loop;

            int slid_index = heliset1->Compatible[input_helix][out_index];
            if (slid_index > 0) {
                auto sh = heliset1->slid_heliset_array[slid_index];
                loop_length += sh->cross;
            }
            internal_energy(loop_length);
            break;
        }
        default: { // multi-loop
            energy = 0; // (пока не реализовано подробно)
            break;
        }
    }
}

// Упрощённые расчёты энергии
void loop::hairpin_energy(int loop_length) {
    energy = 1.0 * loop_length * 1000; // заглушка
}

void loop::internal_energy(int loop_length) {
    energy = 2.0 * loop_length * 1000; // заглушка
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

void foldings::loops_add() {
    // заглушка: создаёт одну простую петлю для демонстрации
    folding.clear();
    for (int i = 0; i < heliset_size; ++i) {
        if (exists[i]) {
            std::vector<int> out;
            folding.push_back(std::make_shared<loop>(i, out, heliset1));
        }
    }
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
