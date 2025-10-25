#include <string>

namespace GlobalConstants {
    constexpr double k_gr = 40;    // chain growth rate constant (c^-1)
    constexpr double k0 = 1.e+7;   // pair formation rate constant (c^-1)
    constexpr double Teta = 1;    // process termination time (c)
    constexpr int M = 1;           // number of runs
    constexpr double threshold_dis = 1.e+4;    // threshold for folding groups
    constexpr double threshold_form = 1.e+4;   // threshold for folding groups
    constexpr double group_perehod = 1.e-2;    // threshold for group transitions
    constexpr int graph_step = 100;    // time step size for graphs 1 and 2
    constexpr int graph_seq = 5;       // number of time slices for graph 3
    constexpr double grown_time = 0;   // time when full sequence grew
    constexpr bool print_graph = true;         // whether to print graphs
    constexpr bool print_only_helix_index = true; // print helices in full form
    constexpr bool for_site = true;             // site version or not

    // energy variation parameters
    constexpr double helix_energy_var = 0;    // stacking energy variation (0-40%)
    constexpr double loops_energy_var = 0;    // loop energy variation
    // helix set parameters
    constexpr int minhelix = 1;        // minimal helix size
    constexpr int minpartialhelix = 1; // minimal helix fragment size
    constexpr double helix_threshold = 7000; // helix cutoff threshold
    constexpr bool if_GU_val = true;    // allow terminal GU pairs
    constexpr int minloop = 1;
    constexpr int min_energy = 1;     
    constexpr int min_stack = 1;       // min paired nucleotides in structure

}