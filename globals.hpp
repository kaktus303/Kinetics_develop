// global_data.hpp
#pragma once
#include <vector>
#include <memory>
#include <string>
#include <map>
#include "folding.hpp"
#include <unordered_map>
class loop;
class foldings;
class heliset;
class pairset;
struct VectorBoolHash {
    std::size_t operator()(const std::vector<bool>& v) const {
        std::size_t h = 0;
        for (bool b : v) {
            h ^= std::hash<bool>()(b) + 0x9e3779b9 + (h << 6) + (h >> 2);
        }
        return h;
    }
};
extern std::map<std::vector<int>, std::shared_ptr<loop>> loops_list;
extern std::vector<std::shared_ptr<foldings>> foldings_list;
extern std::string main_sequence;
extern double slow_ribosome_mult;
extern std::vector<std::vector<double>> poly_hists_global;
extern std::map<std::string, double> codon_multipliers;
extern double default_codon_mult;
extern int global_iter;
extern std::vector<std::vector<double>> history;
extern int now_run;

using StateKey = std::vector<uint64_t>;

struct StateKeyHash {
    std::size_t operator()(const StateKey& key) const {
        std::size_t hash = 0;
        for (uint64_t word : key) {
            hash ^= word + 0x9e3779b97f4a7c15ULL + (hash << 6) + (hash >> 2);
        }
        return hash;
    }
};

struct StateKeyEqual {
    bool operator()(const StateKey& lhs, const StateKey& rhs) const {
        return lhs == rhs;
    }
};

// Преобразование маски пар в компактный битовый ключ состояния
StateKey make_state_key(const std::vector<bool>& exists_pairs);
StateKey make_state_key(const std::vector<int>& exists_pairs);

extern std::unordered_map<StateKey, int, StateKeyHash, StateKeyEqual> state_map;

// Кэш энергий состояний: маска пар -> folding_energy.
// Валиден, пока в процессе один heliset/pairset и неизменный конфиг.
extern std::unordered_map<StateKey, double, StateKeyHash, StateKeyEqual> energy_cache;

extern double Teta;
extern int M;
extern int graph_step;
extern int k_gr;
extern std::vector<double> rib_graph;
extern std::vector<double> grow_graph;
extern std::vector<double> distance_graph;
extern std::vector<std::vector<double>> ribo_hists_global;
extern std::unordered_map<StateKey, std::vector<bool>, StateKeyHash, StateKeyEqual> helix_cache;
// ====================== RIBOSOME ======================
extern double ribo_speed;      // скорость рибосомы в нуклеотидах за единицу времени (Teta)
extern int    ribo_footprint;  // сколько нуклеотидов перекрывает рибосома (обычно 3)
extern double slow_grow_mult;
int get_index(std::shared_ptr<foldings> f, std::vector<int> not_now_helices);
int get_index_with_pairs(std::shared_ptr<foldings> f, std::vector<int> not_now_pairs);
void loadConfig(const std::string& filename);
int get_or_create_state(const std::vector<bool>& next_mask, std::vector<int> not_now_pairs,
                        std::shared_ptr<heliset> hs, std::shared_ptr<pairset> ps);