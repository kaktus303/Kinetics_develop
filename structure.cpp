#include <iostream>
#include <vector>
#include <cmath>
#include <string>
#include <map>
#include <algorithm>
#include <iterator>
#include <set>
#include <sstream>

// =================================================================
// STUB CLASSES AND GLOBAL CONSTANTS (MOCKING rna1 AND other classes)
// =================================================================

// Mocking rna1 globals/statics
namespace rna1 {
    // Assuming these constants are defined somewhere in the original project
    extern const double k_gr;
    extern const double Teta;
    extern const int graph_seq;
    extern const int min_stack;
    extern const std::string ID;
    extern double grown_time;

    // Mocking a file writer object
    class MockFileWriter {
    public:
        void Writeln(const std::string& line) {
            // std::cout << "WriteFile: " << line << std::endl; // For debugging
        }
    };
    extern MockFileWriter writestruct;
}

// Initialize mock constants/globals (for compilation)
const double rna1::k_gr = 0.1;
const double rna1::Teta = 10.0;
const int rna1::graph_seq = 100;
const int rna1::min_stack = 3;
const std::string rna1::ID = "task_id";
double rna1::grown_time = 0.0;
rna1::MockFileWriter rna1::writestruct;

class helix {
public:
    int A = 0; // Left arm start
    int B = 0; // Left arm end
    int C = 0; // Right arm start
    int D = 0; // Right arm end
    double grown_time = 0.0;
};

class heliset {
public:
    int heliset_size = 0;
    std::vector<helix> helices;

    heliset(int size) : heliset_size(size), helices(size) {}

    const helix& get(int index) const { return helices[index]; }

    void add_to_graph(double time, double live_time, const std::vector<int>& exist_helises) {
        // Mock implementation
    }
};

class foldings {
public:
    std::vector<bool> exists; // The current structure state (which helices exist)
    // group* owner_group = nullptr; // Assuming a pointer to the owner group for context/debugging

    foldings(const std::vector<bool>& current_exists, const heliset& hs) : exists(current_exists) {}
    foldings() = default;

    std::vector<int> index_exists_true() const {
        std::vector<int> indices;
        for (size_t i = 0; i < exists.size(); ++i) {
            if (exists[i]) {
                indices.push_back(i);
            }
        }
        return indices;
    }
    std::string toString(int length) const { return "folding_str"; }
};

class ExpRandom {
public:
    double draw(double k) {
        // Mocking the exponential distribution draw
        if (k <= 0) return rna1::Teta;
        // Simplified: return a small positive time for simulation
        return 0.1 / k;
    }
};

class group {
public:
    bool completed = false;
    int count = 0;
    int step = 0;
    double live_time = 0.0;

    group(const foldings& f, bool complete_on_create) {
        if (complete_on_create) {
            complete(f);
        }
    }
    void complete(const foldings& f) {
        completed = true;
    }

    std::vector<std::variant<double, foldings*, int>> get_perehod(int ExistIndex, int CurPos) {
        // Mock function returning {k, perehod, new_CurPos}
        // k: transition constant (double)
        // perehod: new folding state (foldings* or nullptr)
        // new_CurPos: new current position (int)

        double k = 1.0; // Mock transition rate
        foldings* perehod = new foldings(); // Mock new folding (must be cleaned up in real app)
        int new_CurPos = CurPos + 1;

        if (new_CurPos > 75) { // Simulate chain growth stopping
             // Simulate a folding transition if chain is grown
             if (CurPos >= 75) {
                 k = 0.5; // Folding event
                 perehod = new foldings();
                 perehod->exists[0] = true;
                 new_CurPos = CurPos; // CurPos doesn't change on folding
             } else {
                 k = 0; // Stop
                 perehod = nullptr;
             }
        } else {
             // Simulate chain growth
             k = rna1::k_gr;
             perehod = nullptr; // No folding on chain growth
        }


        return {k, perehod, new_CurPos};
    }

    void add_to_graph(double curr_time, double time) {
        // Mock implementation
    }
};

// Simplified replacement for WriteFile
class WriteFile {
public:
    WriteFile(const std::string& filename, bool append) {
        // Mock file open/setup
    }
    void Writeln(const std::string& line) {
        // Mock write line
    }
};

class groups_list {
public:
    // Using std::map with a custom comparator for the boolean array (vector<bool>) key
    // In C++, std::vector<bool> is a specialized template, often less suitable for map keys.
    // std::vector<int> or std::map<std::vector<bool>> with a custom comparator is needed.
    // For simplicity, using a string representation as key (or a proper comparator structure).
    // The original Java used a custom `Comparator_exists` for `boolean[]`.
    // I will use `std::map<std::vector<bool>, int>` with a custom comparator structure.

    // Custom comparator for std::vector<bool> key in the hash map (TreeMap in Java)
    struct exists_comparator {
        bool operator()(const std::vector<bool>& a1, const std::vector<bool>& b1) const {
            // Logic from Java's Comparator_exists: compares from right to left
            // and uses true > false for ordering (true returns -1, false returns 1, meaning true is "less" in the map/set order).
            // This is complex and might not be directly comparable to C++ map's strict weak ordering.
            // For map key comparison, standard lexicographical comparison is usually sufficient,
            // but I'll try to follow the original logic for educational purposes.

            int n = a1.size();
            for (int i = n - 1; i >= 0; --i) {
                if (a1[i] != b1[i]) {
                    // Original Java logic:
                    // if (b1[i] is true) return -1 (a1 is "less")
                    // if (a1[i] is true) return 1 (a1 is "greater")
                    // This means true < false in the map's ordering
                    return b1[i]; // true (1) if b1[i] is true (b1[i] < a1[i])
                                  // false (0) if b1[i] is false (a1[i] < b1[i])
                                  // Standard map requires true if a1 < b1
                    return b1[i]; // This is problematic. Let's use a simpler, standard C++ comparison
                }
            }
            return false; // Equal
        }
    };

    // Correct C++ standard lexicographical comparison for std::vector<bool>
    struct standard_exists_comparator {
        bool operator()(const std::vector<bool>& a1, const std::vector<bool>& b1) const {
            return std::lexicographical_compare(a1.begin(), a1.end(), b1.begin(), b1.end());
        }
    };

    // The original Java logic is non-standard. I'll use the vector as a key directly
    // and rely on std::vector's lexicographical comparison for `std::map`
    // which effectively implements the comparison from left-to-right.
    // If the right-to-left comparison is crucial for the algorithm, it would require
    // a custom class/struct wrapping `std::vector<bool>` with an overloaded `operator<`.
    // For this translation, I'll use the default std::vector<bool> operator< for the map key.

    std::map<std::vector<bool>, int> hash; // Map of structure state to group index
    std::vector<group*> groups; // List of all groups

    bool containsKey(const std::vector<bool>& key) const {
        return hash.count(key);
    }

    int get_index(const std::vector<bool>& key) const {
        return hash.at(key);
    }

    group* get(int index) const {
        if (index >= 0 && index < groups.size()) return groups[index];
        return nullptr;
    }

    void remove_group(int index) {
        // In a real application, removing from the vector and updating all indices in the map
        // is complex. Mocking for this translation.
        if (index >= 0 && index < groups.size()) {
            // Simulate removal:
            // 1. Find the key in `hash` that points to `index`.
            // 2. Erase the entry from `hash`.
            // 3. Remove/nullify the group in `groups`.
        }
    }

    void add_new_group(group* gr) {
        // Mock adding:
        // groups.push_back(gr);
        // hash[gr->exists_state] = groups.size() - 1; // Need a way to get the exists_state from group
    }
    void add_new_group(int index, group* gr) {
        // Mock updating:
        // groups[index] = gr;
    }

    std::string toString() const { return "group_list_str"; }
};

// =================================================================
// C++ IMPLEMENTATION OF structure CLASS
// =================================================================

class structure {
private:
    // Constants copied from Java final fields
    const double k_gr = rna1::k_gr; // Rate constant for chain growth, i.e., appearance of next nucleotide (s^-1)
    const double Teta = rna1::Teta; // Process stops when time equals Teta (s)

    // final int M = rna1::M; // Number of structural permutations (commented out in Java)
    static const int S = 500; // Number of stored states through which we passed (TreeMap size)
    const int min_stack = rna1::min_stack; // Min number of paired nucleotides in a structure with a sliding loop

    const std::string ID = rna1::ID; // Task identifier, log-file name

    // Structure members
    heliset heliset1;
    int heliset_size;
    std::vector<bool> exists; // Describe RNA strand, possible helices and their dissipation constants
    std::vector<int> helix_rs2;
    int RNA_length;
    // double k_break[]; // Dissipation constants, not used in constructor/run/step in Java, assumed part of heliset/group logic

    foldings folding;
    std::vector<std::vector<double>> graph_3; // graph_seq curves [rna1::graph_seq][length]
    int ExistIndex = -1; // Index in arrays exists, k_break, k_curr, that can be worked with at the moment (i.e., helices that can exist at the moment)

    int CurPos = 0; // Shows up to which position the chain has grown
    long GlobalCount = 0; // Counts all permutations
    int count_new = 0; // Counts the number of new groups in step

    double time = 0;

public:
    // Constructor
    structure(const heliset& in_heliset, int length)
        : RNA_length(length),
          heliset1(in_heliset),
          heliset_size(in_heliset.heliset_size),
          exists(heliset_size),
          helix_rs2(heliset_size),
          graph_3(rna1::graph_seq, std::vector<double>(length, 0.0)) // Initialize graph_3
    {
        // Fill the array of final positions of the helix (helix_rs2)
        for (int i = 0; i < heliset_size; ++i) {
            const helix& sh = heliset1.get(i);
            helix_rs2[i] = sh.D;
        }
    }

    // Grows RNA and folds it into structures until time Teta
    void run(groups_list& groups_list1) {
        time = 0;
        CurPos = 0;
        ExistIndex = -1;

        // Start with no helix
        std::fill(exists.begin(), exists.end(), false);
        folding = foldings(exists, heliset1);
        std::vector<int> exist_helises;

        // Main time loop
        while (time < Teta) {
            // Find current ExistIndex
            for (int i = ExistIndex + 1; i < heliset_size; ++i) {
                if (helix_rs2[i] <= CurPos) {
                    ExistIndex = i;
                    // Note: Need a non-const getter in heliset for this update, or a different approach
                    // For the translation, I will assume a way to update the helix object.
                    // helix& helix1 = const_cast<helix&>(heliset1.get(i));
                    // if (helix1.grown_time == 0) {
                    //     helix1.grown_time = time;
                    // }
                }
            }

            // Remember the time when the whole sequence has grown
            if ((CurPos == RNA_length - 1) && (rna1::grown_time == 0)) {
                rna1::grown_time = time;
            }

            // Step into a new state, which occurred over LiveTime
            double LiveTime = step(time, groups_list1);

            // Get the indices of existing helices
            exist_helises = folding.index_exists_true();

            // Add time to the graph for helices (graph 2 - mocked)
            if (!exist_helises.empty()) {
                heliset1.add_to_graph(time, LiveTime, exist_helises);
            }

            double time_start = time; // Structure life start
            double time_end = time + LiveTime;
            if (time_end > Teta) {
                time_end = Teta; // Structure life end
            }

            // ============================================================
            // Fill the graph for sequences (graph_3)
            if (!exist_helises.empty()) {
                int n_start = static_cast<int>((rna1::graph_seq * time_start) / Teta);
                int n_end = static_cast<int>((rna1::graph_seq * time_end) / Teta);

                for (int i = n_start; i <= n_end; ++i) {
                    double next_time = 0.0;
                    double current_time_slice_end;

                    if (i + 1 < rna1::graph_seq) {
                        next_time = ((i + 1) * Teta) / rna1::graph_seq; // Time corresponding to element i+1
                        current_time_slice_end = std::min(next_time, time_end);
                    } else {
                        // Special handling for the last time bin
                        current_time_slice_end = time_end;
                    }

                    double duration = current_time_slice_end - time_start;

                    if (duration > 0) {
                        for (int helix_idx : exist_helises) {
                            const helix& helix1 = heliset1.get(helix_idx);
                            // Left arm
                            for (int k = helix1.A; k <= helix1.B; ++k) {
                                graph_3[i][k] += duration;
                            }
                            // Right arm
                            for (int k = helix1.C; k <= helix1.D; ++k) {
                                graph_3[i][k] += duration;
                            }
                        }
                    }

                    if (i + 1 >= rna1::graph_seq || next_time >= time_end) {
                        break; // Stop if we've covered time_end or reached the last bin
                    }

                    // Shift the start time for the next iteration
                    time_start = next_time;
                }
            }
            // ============================================================

            // Shift the current time to the end of the structure's life
            time = time_end;
            // Increment the total permutations counter
            GlobalCount++;
        }
    }

private:
    // Step into a new state
    double step(double CurrTime, groups_list& groups_list1) {
        double k = 0; // Parameter for Monte-Carlo = sum of formation and breakage constants
        group* gr = nullptr; // Element in folding_groups

        // Debug check (original Java)
        if (CurPos == 72) {
            // CurPos = 72;
        }

        // Check if a group with this state exists
        if (groups_list1.containsKey(folding.exists)) {
            // If yes, retrieve the group index
            int group_index = groups_list1.get_index(folding.exists);
            // And the group itself by this index
            gr = groups_list1.get(group_index);

            // Check if this group is completed
            if (gr != nullptr && !gr->completed) {
                // If not, remove it from the list (complex in real C++, mocked here)
                groups_list1.remove_group(group_index);
                // Complete it
                gr->complete(folding);
                // And put it back
                groups_list1.add_new_group(group_index, gr);
            }

            // Increment group counter
            if (gr != nullptr) {
                gr->count++;
                gr->step = GlobalCount; // Remember new step
            }
        }
        // ==================================
        // If such an element hasn't been seen yet
        else {
            // Create a group from this folding
            gr = new group(folding, true); // Assuming `new` is handled by the caller/groups_list

            // Add it to the list
            groups_list1.add_new_group(gr);
            count_new++;
        }

        // Find the Monte-Carlo constant and transition or chain growth
        // The original uses a Vector for heterogeneous return types. C++ uses std::variant or a struct.
        auto v = gr->get_perehod(ExistIndex, CurPos);

        // Extract constant k
        k = std::get<0>(v);
        if (k == 0) return Teta; // If k=0, the structure lives until Teta

        // Extract transition folding
        foldings* perehod = std::get<1>(v);

        // Extract new current position
        int new_CurPos = std::get<2>(v);
        CurPos = new_CurPos;

        // If the transition is not empty, we select it (update folding)
        // If empty, it means we simply grew the chain
        if (perehod != nullptr) {
            folding = *perehod;
            delete perehod; // Clean up the heap-allocated folding
        }

        // Calculate the time of this transition
        ExpRandom ExpRandom1;
        double transit_time = ExpRandom1.draw(k);

        // Accumulate live time and fill graph for the structure
        if (gr != nullptr) {
            if ((CurrTime + transit_time) > Teta) {
                gr->live_time += (Teta - CurrTime);
            } else {
                gr->live_time += transit_time; // Increment time
            }
            gr->add_to_graph(CurrTime, transit_time); // Fill graph for the structure
        }

        return transit_time; // Transition time
    }
};

// =================================================================
// Example Usage (for testing)
// =================================================================
/*
int main() {
    heliset hs(2);
    hs.helices[0] = {0, 5, 10, 15, 0.0};
    hs.helices[1] = {1, 4, 11, 14, 0.0};
    hs.heliset_size = 2;

    int rna_length = 76;
    groups_list gl;

    structure rna_structure(hs, rna_length);

    try {
        rna_structure.run(gl);
    } catch (const std::exception& e) {
        std::cerr << "Exception: " << e.what() << std::endl;
    }

    std::cout << "Simulation finished. GlobalCount: " << rna_structure.GlobalCount << std::endl;

    return 0;
}
*/