// global_data.hpp
#pragma once
#include <vector>
#include <vector>
#include <memory>
#include <string>
#include <map>
#include "folding.hpp"
#include <unordered_map>
class loop;
class foldings;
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
// Старое
// std::unordered_map<std::vector<bool>, int, VectorBoolHash> map;

// Новое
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

extern std::unordered_map<StateKey, int, StateKeyHash, StateKeyEqual> state_map;
extern double Teta;
extern int M;
extern int graph_step;
extern int k_gr;
// Добавь вместе с другими map
extern std::unordered_map<StateKey, std::vector<bool>, StateKeyHash, StateKeyEqual> helix_cache;
// ====================== RIBOSOME ======================
extern double ribo_speed;      // скорость рибосомы в нуклеотидах за единицу времени (Teta)
extern int    ribo_footprint;  // сколько нуклеотидов перекрывает рибосома (обычно 3)
int get_index(std::shared_ptr<foldings> f, std::vector<int> not_now_helices);
int get_index_with_pairs(std::shared_ptr<foldings> f, std::vector<int> not_now_pairs);

