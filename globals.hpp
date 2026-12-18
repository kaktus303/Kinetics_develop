// Параметры запуска, кэши состояний и объединение результатов OpenMP.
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

// Каждый поток накапливает время в собственных состояниях до merge_thread_foldings.
extern thread_local std::map<std::vector<int>, std::shared_ptr<loop>> loops_list;
extern thread_local std::vector<std::shared_ptr<foldings>> foldings_list;
extern std::string main_sequence;
extern double slow_ribosome_mult;
extern std::vector<std::vector<double>> poly_hists_global;
extern std::map<std::string, double> codon_multipliers;
extern double default_codon_mult;
extern long long global_iter;

using StateKey = std::vector<uint64_t>;

struct StateKeyHash
{
    /// Комбинирует слова битовой маски в хэш состояния.
    std::size_t operator()(const StateKey &key) const
    {
        std::size_t hash = 0;
        for (uint64_t word : key)
        {
            hash ^= word + 0x9e3779b97f4a7c15ULL + (hash << 6) + (hash >> 2);
        }
        return hash;
    }
};

struct StateKeyEqual
{
    /// Сравнивает все слова масок, включая случай совпадения хэшей.
    bool operator()(const StateKey &lhs, const StateKey &rhs) const
    {
        return lhs == rhs;
    }
};

// Преобразование маски пар в компактный битовый ключ состояния
StateKey make_state_key(const std::vector<bool> &exists_pairs);

// Ссылка действительна до следующего вызова в том же потоке.
const StateKey &make_state_key_tl(const std::vector<bool> &exists_pairs);

extern thread_local std::unordered_map<StateKey, int, StateKeyHash, StateKeyEqual> state_map;

// Каждый сегмент кэша допускает одновременное чтение. Вставка блокирует только свой сегмент.
constexpr size_t CACHE_SHARDS = 64;

template <typename V> struct ShardedCache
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

    /// Определяет сегмент для чтения и записи ключа.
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

    /// Удаляет записи и обнуляет статистику сегментов.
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

    /// Суммирует попадания по всем сегментам.
    uint64_t hits_total() const
    {
        uint64_t t = 0;
        for (auto &shard : shards)
            t += shard.hits.load(std::memory_order_relaxed);
        return t;
    }

    /// Суммирует промахи по всем сегментам.
    uint64_t misses_total() const
    {
        uint64_t t = 0;
        for (auto &shard : shards)
            t += shard.misses.load(std::memory_order_relaxed);
        return t;
    }

    /// Подсчитывает сохранённые ключи под блокировками чтения.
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

// Валиден, пока в процессе один heliset/pairset и неизменный конфиг
// (при смене energy_model/температуры между запусками вызывать clear()).
extern ShardedCache<double> energy_cache_shared;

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

extern double ribo_speed;  // скорость рибосомы в нуклеотидах за единицу времени (Teta)
extern int ribo_footprint; // сколько нуклеотидов перекрывает рибосома (обычно 3)
extern double slow_grow_mult;
void loadConfig(const std::string &filename);
int get_or_create_state(const std::vector<bool> &next_mask, const std::vector<int> &not_now_pairs,
                        const std::shared_ptr<heliset> &hs, const std::shared_ptr<pairset> &ps);

// Общий (shared) список состояний после параллельной секции.
extern std::vector<std::shared_ptr<foldings>> merged_foldings_list;
extern std::unordered_map<StateKey, int, StateKeyHash, StateKeyEqual> merged_state_map;
// Сливает thread_local foldings_list текущего потока в merged_foldings_list:
// состояния с одинаковой маской складываются по time_graph и livetime.
// Вызывать только внутри #pragma omp critical!
void merge_thread_foldings();
