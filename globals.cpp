// globals.cpp
#include "globals.hpp"
#include <chrono>
// Здесь создаём сам объект
std::map<std::vector<int>, std::shared_ptr<loop>> loops_list;
std::vector<std::shared_ptr<foldings>> foldings_list;
std::unordered_map<StateKey, int, StateKeyHash, StateKeyEqual> state_map;
std::unordered_map<StateKey, std::vector<bool>, StateKeyHash, StateKeyEqual> helix_cache;
std::string main_sequence;
double Teta;
int M;
int graph_step;
int k_gr;
double slow_ribosome_mult = 0.11;
double slow_grow_mult = 0.01;
std::vector<double> rib_graph;
std::vector<double> grow_graph;
// Там же, где у тебя векторы grow_graph и rib_graph
std::vector<double> distance_graph;
std::vector<std::vector<double>> ribo_hists_global;
std::vector<std::vector<double>> poly_hists_global;
// ====================== RIBOSOME ======================
double ribo_speed = 0.0;       // по умолчанию выключена
int ribo_footprint = 30;
StateKey make_state_key(const std::vector<bool>& exists_pairs)
{
    if (exists_pairs.empty()) return {};

    size_t num_bits = exists_pairs.size();
    size_t num_words = (num_bits + 63) / 64;
    StateKey key(num_words, 0ULL);

    for (size_t i = 0; i < num_bits; ++i) {
        if (exists_pairs[i]) {
            size_t word_idx = i / 64;
            size_t bit_idx  = i % 64;
            key[word_idx] |= (1ULL << bit_idx);
        }
    }
    return key;
}

// Перегрузка для vector<char> или vector<int> если понадобится
StateKey make_state_key(const std::vector<int>& exists_pairs)
{
    std::vector<bool> tmp(exists_pairs.size());
    for (size_t i = 0; i < exists_pairs.size(); ++i)
        tmp[i] = (exists_pairs[i] != 0);
    return make_state_key(tmp);
}
int get_index(std::shared_ptr<foldings> f, std::vector<int> not_now_helices)
{
    StateKey key = make_state_key(f->exists);   // существует_pairs → exists

    auto it = state_map.find(key);
    if (it != state_map.end())
        return it->second;

    f->generate_perehods();
    f->make_now_perehods(not_now_helices);
    f->checked = true;

    int idx = foldings_list.size();
    foldings_list.push_back(f);
    state_map[key] = idx;

    return idx;
}
int get_index_with_pairs(std::shared_ptr<foldings> f, std::vector<int> not_now_pairs)
{
    StateKey key = make_state_key(f->exists_pairs);

    // Сначала проверяем обычный кэш состояний
    auto it = state_map.find(key);
    if (it != state_map.end())
        return it->second;

    // === НОВОЕ: проверяем кэш helices ===
    auto cache_it = helix_cache.find(key);
    if (cache_it != helix_cache.end())
    {
        // Используем уже готовый exists_helices
        f->exists = cache_it->second;
    }
    else
    {
        // Первый раз — делаем реконструкцию и сохраняем в кэш
        f->exists = f->reconstruct_helices_from_bool(f->pairset1);
        helix_cache[key] = f->exists;
    }

    f->generate_perehods_with_pairs();
    f->make_now_perehods_with_pairs(not_now_pairs);
    f->checked = true;

    int idx = foldings_list.size();
    foldings_list.push_back(f);
    state_map[key] = idx;

    return idx;
}