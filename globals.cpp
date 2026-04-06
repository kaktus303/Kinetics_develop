// globals.cpp
#include "globals.hpp"
#include <chrono>
// Здесь создаём сам объект
std::map<std::vector<int>, std::shared_ptr<loop>> loops_list;
std::vector<std::shared_ptr<foldings>> foldings_list;
std::unordered_map<StateKey, int, StateKeyHash, StateKeyEqual> state_map;
std::string main_sequence;
double Teta;
int M;
int graph_step;
int k_gr;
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
int get_index_with_pairs(std::vector<bool> exists, std::vector<int> not_now_pairs, std::shared_ptr<heliset> heliset1, std::shared_ptr<pairset> pairset1)
{
    auto start_time = std::chrono::high_resolution_clock::now();

    StateKey key = make_state_key(exists);

    auto it = state_map.find(key);
    if (it != state_map.end())
    {
        return it->second; // уже существует
    }

    // --- Самая тяжёлая часть ---
    auto f = std::make_shared<foldings>(exists, heliset1, pairset1);
    f->generate_perehods_with_pairs();
    f->make_now_perehods_with_pairs(not_now_pairs);
    f->checked = true;

    int idx = foldings_list.size();
    foldings_list.push_back(f);
    state_map[key] = idx;

    auto end_time = std::chrono::high_resolution_clock::now();
    double duration_ms = std::chrono::duration<double, std::milli>(end_time - start_time).count();

    // Выводим только если создание нового состояния заняло больше 2 мс
    if (duration_ms > 2.0) {
        std::cout << "[TIME] New state created in " << duration_ms 
                  << " ms | Total states: " << foldings_list.size() << "\n";
    }

    return idx;
}