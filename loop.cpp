// loop.cpp
#include "loop.hpp"
//#include "rna1.hpp" // for static energy coefficients

Loop::Loop(int in, const std::vector<int>& out, std::shared_ptr<heliset> input_heliset)
    : input_helix(in), output_helix(out), heliset1(input_heliset) {
    energy_calculation();
}

// void Loop::energy_calculation() {
//     auto in_helix = heliset1->get(input_helix);
//     int loop_length = 0;

//     switch (output_helix.size()) {
//         case 0: { // hairpin
//             loop_length = in_helix->C - in_helix->B - 1;
//             hairpin_energy(loop_length);
//             break;
//         }
//         case 1: { // internal loop or bulge
//             int out_index = output_helix[0];
//             auto out_helix = heliset1->get(out_index);
//             int l_loop = out_helix->A - in_helix->B - 1;
//             int r_loop = in_helix->C - out_helix->D - 1;
//             if (l_loop < 0) l_loop = 0;
//             if (r_loop < 0) r_loop = 0;
//             loop_length = l_loop + r_loop;

//             int slid_index = heliset1->Compatible[input_helix][out_index];
//             if (slid_index > 0) {
//                 auto sh = heliset1->slid_heliset[slid_index];
//                 loop_length += sh->cross;
//             }
//             internal_energy(loop_length);
//             break;
//         }
//         default: { // multi-loop
//             sort();
//             // ... (аналогично Java-логике)
//             // Для краткости опущено — реализуется по тому же принципу
//             internal_energy(loop_length);
//             break;
//         }
//     }
// }

// void Loop::hairpin_energy(int len) {
//     double base = 0.0;
//     if (len == 3) base = 5.7;
//     else if (len == 4 || len == 5 || len == 8) base = 5.6;
//     // ... остальные условия как в Java
//     else if (len >= 30) base = 7.7;

//     energy = base * rna1::energy_loops_coef[/* индекс по len */] * 1000.0;
// }

// void Loop::internal_energy(int len) {
//     double base = 0.0;
//     if (len <= 4) base = 1.7;
//     else if (len == 5) base = 1.8;
//     // ... как в Java
//     else if (len >= 30) base = 3.7;

//     energy = base * rna1::energy_loops_coef[/* индекс +18 */] * 1000.0;
// }

void Loop::sort() {
    std::sort(output_helix.begin(), output_helix.end());
}