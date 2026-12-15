// global_data.hpp
#pragma once
#include <vector>
#include <memory>
#include <string>
#include <map>
#include "folding.hpp"
#include <unordered_map>
#include <shared_mutex>
#include <mutex>
#include <atomic>
#include <cstddef>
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
// thread_local: foldings_list/state_map остаются ПОТОКОВЫМИ — объекты foldings
// накапливают time_graph/livetime по ходу траектории, общими их делать нельзя
// (гонки). Слияние результатов потоков выполняется один раз в конце
// параллельной секции (merge_thread_foldings).
// А вот кэши чистых функций состояния (энергия, реконструкция спиралей) —
// ОБЩИЕ и шардированные, см. ShardedCache ниже: значения детерминированы и
// неизменны после вставки, поэтому дублировать их по потокам нет смысла —
// это лишь раздувает суммарный footprint в T раз и выталкивает всё из LLC.
extern thread_local std::map<std::vector<int>, std::shared_ptr<loop>> loops_list;
extern thread_local std::vector<std::shared_ptr<foldings>> foldings_list;
extern std::string main_sequence;
extern double slow_ribosome_mult;
extern std::vector<std::vector<double>> poly_hists_global;
extern std::map<std::string, double> codon_multipliers;
extern double default_codon_mult;
extern long long global_iter;
extern thread_local int now_run;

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

// Быстрые версии БЕЗ выделения памяти: заполняют переиспользуемый
// thread_local буфер и возвращают ссылку на него. Для горячего пути
// (миллионы вызовов на прогон — heap-аллокация на каждый вызов была
// заметной статьёй расходов).
// ВНИМАНИЕ: буфер перезаписывается следующим вызовом! Если ключ нужен
// ПОСЛЕ операций, которые сами могут вызвать make_state_key_tl
// (например, конструирование foldings -> generate_perehods -> get_state_energy),
// сначала сделайте копию: StateKey key_copy = key;
const StateKey& make_state_key_tl(const std::vector<bool>& exists_pairs);
const StateKey& make_state_key_tl(const std::vector<int>& exists_pairs);

extern thread_local std::unordered_map<StateKey, int, StateKeyHash, StateKeyEqual> state_map;

// ====================== ОБЩИЕ ШАРДИРОВАННЫЕ КЭШИ ======================
// Общий (один на процесс) кэш "маска состояния -> значение" для чистых
// функций состояния. 64 независимых сегмента со своим shared_mutex:
//  - чтения (подавляющее большинство обращений) идут параллельно даже в
//    пределах одного сегмента (shared_lock);
//  - запись блокирует только свой сегмент и только на время вставки —
//    дорогое вычисление значения выполняется БЕЗ удержания блокировки
//    (double-checked: emplace проигнорирует дубликат, значения и так
//    детерминированы и совпадают);
//  - alignas(64): сегменты не делят cache-линии (нет false sharing).
// Хэш ключа вычисляется один раз и используется и для выбора сегмента,
// и внутри unordered_map.
constexpr size_t CACHE_SHARDS = 64;

template <typename V>
struct ShardedCache
{
    struct alignas(64) Shard
    {
        mutable std::shared_mutex mtx;
        std::unordered_map<StateKey, V, StateKeyHash, StateKeyEqual> map;
        // Счётчики — НА cache-линии своего сегмента: глобальные счётчики
        // на всех потоках были бы точкой false sharing при каждом обращении.
        std::atomic<uint64_t> hits{0};
        std::atomic<uint64_t> misses{0};
    };

    Shard shards[CACHE_SHARDS];

    size_t shard_index(const StateKey &key) const
    {
        return StateKeyHash{}(key) % CACHE_SHARDS;
    }

    // Поиск. При успехе копирует значение в out и возвращает true.
    bool find(const StateKey &key, V &out)
    {
        auto &shard = shards[shard_index(key)];
        {
            std::shared_lock<std::shared_mutex> lock(shard.mtx);
            auto it = shard.map.find(key);
            if (it != shard.map.end())
            {
                out = it->second;
                shard.hits.fetch_add(1, std::memory_order_relaxed);
                return true;
            }
        }
        shard.misses.fetch_add(1, std::memory_order_relaxed);
        return false;
    }

    // Вставка значения, уже вычисленного без блокировки.
    void insert(const StateKey &key, const V &value)
    {
        auto &shard = shards[shard_index(key)];
        std::unique_lock<std::shared_mutex> lock(shard.mtx);
        shard.map.emplace(key, value); // дубликат от другого потока — не страшен
    }

    void clear()
    {
        for (auto &shard : shards)
        {
            std::unique_lock<std::shared_mutex> lock(shard.mtx);
            shard.map.clear();
            shard.hits.store(0, std::memory_order_relaxed);
            shard.misses.store(0, std::memory_order_relaxed);
        }
    }

    uint64_t hits_total() const
    {
        uint64_t t = 0;
        for (auto &shard : shards)
            t += shard.hits.load(std::memory_order_relaxed);
        return t;
    }

    uint64_t misses_total() const
    {
        uint64_t t = 0;
        for (auto &shard : shards)
            t += shard.misses.load(std::memory_order_relaxed);
        return t;
    }

    size_t size() const
    {
        size_t total = 0;
        for (auto &shard : shards)
        {
            std::shared_lock<std::shared_mutex> lock(shard.mtx);
            total += shard.map.size();
        }
        return total;
    }

    // Число 64-битных слов в ключе первой попавшейся записи (0, если пусто)
    size_t key_words_sample() const
    {
        for (auto &shard : shards)
        {
            std::shared_lock<std::shared_mutex> lock(shard.mtx);
            if (!shard.map.empty())
                return shard.map.begin()->first.size();
        }
        return 0;
    }
};

// Кэш энергий состояний: маска пар -> folding_energy. Общий на все потоки.
// Валиден, пока в процессе один heliset/pairset и неизменный конфиг
// (при смене energy_model/температуры между запусками вызывать clear()).
extern ShardedCache<double> energy_cache_shared;

// Кэш реконструкции спиралей: маска пар -> вектор exists спиралей. Общий.
extern ShardedCache<std::vector<bool>> helix_cache_shared;

// Печать статистики общих кэшей (размеры, оценка памяти, hit-rate).
void print_cache_stats();

extern double Teta;
extern int M;
extern int graph_step;
extern int k_gr;
extern std::vector<double> rib_graph;
extern std::vector<double> grow_graph;
extern std::vector<double> distance_graph;
extern std::vector<std::vector<double>> ribo_hists_global;
// ====================== RIBOSOME ======================
extern double ribo_speed;      // скорость рибосомы в нуклеотидах за единицу времени (Teta)
extern int    ribo_footprint;  // сколько нуклеотидов перекрывает рибосома (обычно 3)
extern double slow_grow_mult;
int get_index(std::shared_ptr<foldings> f, std::vector<int> not_now_helices);
int get_index_with_pairs(std::shared_ptr<foldings> f, const std::vector<int> &not_now_pairs);
void loadConfig(const std::string& filename);
int get_or_create_state(const std::vector<bool>& next_mask, const std::vector<int> &not_now_pairs,
                        const std::shared_ptr<heliset> &hs, const std::shared_ptr<pairset> &ps);

// ====================== СЛИЯНИЕ РЕЗУЛЬТАТОВ ПОТОКОВ ======================
// Общий (shared) список состояний после параллельной секции.
extern std::vector<std::shared_ptr<foldings>> merged_foldings_list;
extern std::unordered_map<StateKey, int, StateKeyHash, StateKeyEqual> merged_state_map;
// Сливает thread_local foldings_list текущего потока в merged_foldings_list:
// состояния с одинаковой маской складываются по time_graph и livetime.
// Вызывать только внутри #pragma omp critical!
void merge_thread_foldings();
