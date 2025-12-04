#include <string>
#pragma once
namespace GlobalConstants
{
    inline constexpr double k_gr = 40;                   // chain growth rate constant (c^-1)
    inline constexpr double k0 = 1.e+6;                  // pair formation rate constant (c^-1)
    inline constexpr double Teta = 10;                    // process termination time (c)
    inline constexpr int M = 1000;                          // number of runs
    inline constexpr double threshold_dis = 1.e+4;       // threshold for folding groups
    inline constexpr double threshold_form = 1.e+4;      // threshold for folding groups
    inline constexpr double group_perehod = 1.e-2;       // threshold for group transitions
    inline constexpr int graph_step = 10;               // time step size for graphs 1 and 2
    inline constexpr int graph_seq = 5;                  // number of time slices for graph 3
    inline constexpr double grown_time = 0;              // time when full sequence grew
    inline constexpr bool print_graph = true;            // whether to print graphs
    inline constexpr bool print_only_helix_index = true; // print helices in full form
    inline constexpr bool for_site = true;               // site version or not// скорость образования пары
    inline constexpr double R = 1.987;                   // газовая постоянная (кал/моль·K)
    inline constexpr double T = 310.0;                   // температура в Кельвинах
    inline constexpr double RT = R * T;                  // произведение R*T
    // energy variation parameters
    inline constexpr double helix_energy_var = 0; // stacking energy variation (0-40%)
    inline constexpr double loops_energy_var = 0; // loop energy variation
    // helix set parameters
    inline constexpr int minhelix = 3;                // minimal helix size
    inline constexpr int minpartialhelix = 1;         // minimal helix fragment size
    inline constexpr double helix_threshold = 700000; // helix cutoff threshold
    inline constexpr bool if_GU_val = true;           // allow terminal GU pairs
    inline constexpr int minloop = 1;
    inline constexpr int min_energy = 1;
    inline constexpr int min_stack = 1; // min paired nucleotides in structure

}