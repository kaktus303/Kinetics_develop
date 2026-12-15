// globals.cpp
#include "globals.hpp"
#include <chrono>
#include <sstream>
#include <stdexcept>
#include <set>
#include "constants.h"
#include <iostream>
#ifdef _OPENMP
#include <omp.h>
#endif
// Здесь создаём сам объект
thread_local std::map<std::vector<int>, std::shared_ptr<loop>> loops_list;
thread_local std::vector<std::shared_ptr<foldings>> foldings_list;
thread_local std::unordered_map<StateKey, int, StateKeyHash, StateKeyEqual> state_map;
// Общие шардированные кэши (одни на процесс, все потоки работают с ними
// через shared_lock/unique_lock — см. globals.hpp).
// Раньше были thread_local: каждый поток дублировал один и тот же
// справочник, суммарный footprint рос пропорционально числу потоков и
// выталкивал рабочие данные из LLC — главная причина просадки
// масштабирования. Дублирование было бессмысленным: значения
// детерминированы и неизменны после вставки.
ShardedCache<double> energy_cache_shared;
ShardedCache<std::vector<bool>> helix_cache_shared;
// Общие структуры для слияния результатов потоков
std::vector<std::shared_ptr<foldings>> merged_foldings_list;
std::unordered_map<StateKey, int, StateKeyHash, StateKeyEqual> merged_state_map;
std::string main_sequence;
double Teta;
int M;
int graph_step;
int k_gr;
double slow_ribosome_mult = 0.11;
double slow_grow_mult = 0.01;
long long global_iter = 0;
std::map<std::string, double> codon_multipliers;
double default_codon_mult = 1.0;
std::vector<double> rib_graph;
std::vector<double> grow_graph;
// Там же, где у тебя векторы grow_graph и rib_graph
std::vector<double> distance_graph;
std::vector<std::vector<double>> ribo_hists_global;
std::vector<std::vector<double>> poly_hists_global;
thread_local int now_run;
// ====================== RIBOSOME ======================
double ribo_speed = 0.0; // по умолчанию выключена
int ribo_footprint = 30;
StateKey make_state_key(const std::vector<bool> &exists_pairs)
{
    if (exists_pairs.empty())
        return {};

    size_t num_bits = exists_pairs.size();
    size_t num_words = (num_bits + 63) / 64;
    StateKey key(num_words, 0ULL);

    for (size_t i = 0; i < num_bits; ++i)
    {
        if (exists_pairs[i])
        {
            size_t word_idx = i / 64;
            size_t bit_idx = i % 64;
            key[word_idx] |= (1ULL << bit_idx);
        }
    }
    return key;
}

// Перегрузка для vector<char> или vector<int> если понадобится
StateKey make_state_key(const std::vector<int> &exists_pairs)
{
    std::vector<bool> tmp(exists_pairs.size());
    for (size_t i = 0; i < exists_pairs.size(); ++i)
        tmp[i] = (exists_pairs[i] != 0);
    return make_state_key(tmp);
}

// ============================================================================
// Быстрые версии без аллокаций: переиспользуемый thread_local буфер.
// Правила использования — см. globals.hpp: буфер перезаписывается каждым
// вызовом, поэтому на путях с последующим конструированием foldings
// (которое внутри снова вызывает make_state_key_tl через get_state_energy)
// копию ключа надо сделать ДО конструирования.
// ============================================================================
static thread_local StateKey tls_state_key;

const StateKey &make_state_key_tl(const std::vector<bool> &exists_pairs)
{
    size_t num_bits = exists_pairs.size();
    size_t num_words = (num_bits + 63) / 64;
    if (tls_state_key.size() != num_words)
        tls_state_key.assign(num_words, 0ULL);
    else
        std::fill(tls_state_key.begin(), tls_state_key.end(), 0ULL);

    for (size_t i = 0; i < num_bits; ++i)
    {
        if (exists_pairs[i])
            tls_state_key[i / 64] |= (1ULL << (i % 64));
    }
    return tls_state_key;
}

const StateKey &make_state_key_tl(const std::vector<int> &exists_pairs)
{
    size_t num_bits = exists_pairs.size();
    size_t num_words = (num_bits + 63) / 64;
    if (tls_state_key.size() != num_words)
        tls_state_key.assign(num_words, 0ULL);
    else
        std::fill(tls_state_key.begin(), tls_state_key.end(), 0ULL);

    for (size_t i = 0; i < num_bits; ++i)
    {
        if (exists_pairs[i] != 0)
            tls_state_key[i / 64] |= (1ULL << (i % 64));
    }
    return tls_state_key;
}

int get_index_with_pairs(std::shared_ptr<foldings> f, const std::vector<int> &not_now_pairs)
{
    const StateKey &key_ref = make_state_key_tl(f->exists_pairs);

    // Сначала проверяем обычный кэш состояний
    auto it = state_map.find(key_ref);
    if (it != state_map.end())
        return it->second;

    // Промах: дальше может последовать generate_perehods_with_pairs ->
    // get_state_energy -> make_state_key_tl, который перезапишет буфер.
    // Делаем собственную копию ключа до любых таких вызовов.
    StateKey key = key_ref;

    // === проверяем общий кэш helices ===
    std::vector<bool> cached_exists;
    if (helix_cache_shared.find(key, cached_exists))
    {
        // Используем уже готовый exists_helices
        f->exists = std::move(cached_exists);
    }
    else
    {
        // Первый раз — делаем реконструкцию (вне блокировки) и сохраняем
        f->exists = f->reconstruct_helices_from_bool(f->pairset1);
        helix_cache_shared.insert(key, f->exists);
    }

    f->generate_perehods_with_pairs();
    f->make_now_perehods_with_pairs(not_now_pairs);
    f->checked = true;

    int idx = foldings_list.size();
    foldings_list.push_back(f);
    state_map[key] = idx;

    return idx;
}
// Вспомогательная функция для удаления пробелов
std::string trim(const std::string &s)
{
    auto start = s.find_first_not_of(" \t\r\n");
    auto end = s.find_last_not_of(" \t\r\n");
    return (start == std::string::npos) ? "" : s.substr(start, end - start + 1);
}
void normalize(std::map<std::string, double> &codon_multipliers)
{
    if (codon_multipliers.empty())
        return;

    // 1. Складываем все значения
    double sum = 0.0;
    for (const auto &[_, val] : codon_multipliers)
    {
        sum += val;
    }

    // 2. Защита от деления на ноль
    if (sum == 0.0)
    {
        throw std::runtime_error("Сумма значений равна 0. Нормировка невозможна.");
    }

    // 3. Делим каждый элемент на сумму
    for (auto &[_, val] : codon_multipliers)
    {
        val /= sum;
    }
}
namespace
{
struct EnergyRow
{
    int *values;
    size_t size;
};

std::map<std::string, EnergyRow> energy_rows()
{
    using namespace GlobalConstants;
    std::map<std::string, EnergyRow> rows;
    rows["harpi_G"] = {harpi_G, std::size(harpi_G)};
    rows["bulge_G"] = {bulge_G, std::size(bulge_G)};
    rows["inter_G"] = {inter_G, std::size(inter_G)};
    rows["Asymmetry"] = {Asymmetry, std::size(Asymmetry)};
    const char *pairs[] = {"AU", "CG", "UG", "GU", "UA", "GC"};
    for (int i = 0; i < 6; ++i)
        rows[std::string("FreeEnergy.") + pairs[i]] = {FreeEnergy + 6 * i, 6};
    rows["FreeEnergy.other"] = {FreeEnergy + 36, 1};

    const std::string bases = "ACGU";
    for (int i = 0; i < 4; ++i)
        for (int j = 0; j < 4; ++j)
        {
            const std::string pair = bases.substr(i, 1) + bases[j];
            rows["Dangl_5_EndGain." + pair] = {Dangl_5_EndGain[i][j], 4};
            rows["Dangl_3_EndGain." + pair] = {Dangl_3_EndGain[i][j], 4};
            for (int k = 0; k < 4; ++k)
                rows["MismatchGain." + pair + bases[k]] = {MismatchGain[i][j][k], 4};
        }
    return rows;
}
}

void loadConfig(const std::string &filename)
{
    std::ifstream file(filename);
    if (!file.is_open())
    {
        std::cerr << "[ERROR] Could not open config file: " << filename << std::endl;
        return;
    }

    const auto rows = energy_rows();
    std::set<std::string> seen;
    size_t line_number = 0;
    std::string line;
    while (std::getline(file, line))
    {
        ++line_number;
        line = trim(line);
        if (line.rfind("energy.", 0) == 0)
        {
            const auto sep = line.find_first_of("=:");
            const auto key = trim(line.substr(0, sep));
            const auto where = filename + ":" + std::to_string(line_number) + " " + key;
            const auto it = rows.find(key.substr(7));
            if (sep == std::string::npos || it == rows.end())
                throw std::runtime_error(where + " — неизвестная строка или нет разделителя");
            if (!seen.insert(key).second)
                throw std::runtime_error(where + " — повтор строки");
            const auto &row = it->second;
            std::istringstream input(line.substr(sep + 1));
            std::string token;
            size_t n = 0;
            while (input >> token && token.front() != '#')
            {
                int value;
                std::istringstream number(token);
                if (n == row.size || !(number >> value) || !number.eof())
                    throw std::runtime_error(where + " — лишнее или неверное значение " + token);
                row.values[n++] = value;
            }
            if (n != row.size)
                throw std::runtime_error(where + " — ожидается чисел: " + std::to_string(row.size));
            continue;
        }

        // Пропускаем пустые строки и комментарии
        if (line.empty() || line[0] == '#')
            continue;

        // Ищем первый разделитель (либо '=', либо ':')
        size_t sep_pos = line.find_first_of("=:");
        if (sep_pos != std::string::npos)
        {
            std::string key = trim(line.substr(0, sep_pos));
            std::string value = trim(line.substr(sep_pos + 1));

            if (value.empty())
                continue;

            // 1. Основные параметры
            if (key == "main_sequence")
                main_sequence = value;
            else if (key == "Teta")
                Teta = std::stod(value);
            else if (key == "M")
                M = std::stoi(value);
            else if (key == "graph_step")
                graph_step = std::stoi(value);
            else if (key == "ribo_speed")
                ribo_speed = std::stod(value);
            else if (key == "ribo_footprint")
                ribo_footprint = std::stoi(value);
            else if (key == "slow_ribosome_mult")
                slow_ribosome_mult = std::stod(value);
            else if (key == "k_gr")
                k_gr = std::stoi(value);
            else if (key == "slow_grow_mult")
                slow_grow_mult = std::stod(value);
            else if (key == "DEFAULT_CODON_MULT")
                default_codon_mult = std::stod(value);
            else if (key == "temperature")
                GlobalConstants::set_temperature(std::stod(value));
            else if (key == "energy_model")
            {
                // old = исходная модель (if-цепочки), new = модель AskDesign
                if (value == "old" || value == "0")
                    GlobalConstants::energy_model = 0;
                else if (value == "new" || value == "1")
                    GlobalConstants::energy_model = 1;
                else
                    std::cerr << "[WARN] energy_model: неизвестное значение '" << value
                              << "' (ожидается old или new)\n";
            }

            // 2. Кодоны (ключ из 3-х букв)
            else if (key.length() == 3)
            {
                // Приводим кодон к верхнему регистру для надежности
                std::string codon = key;
                for (char &c : codon)
                    c = std::toupper(c);
                codon_multipliers[codon] = std::stod(value);
            }
        }
    }

    std::cout << "[INFO] Config loaded. Sequence length: " << main_sequence.length() << std::endl;
    std::cout << "[INFO] Temperature = " << GlobalConstants::T_celsius << " C" << std::endl;
    std::cout << "[INFO] Energy model = " << (GlobalConstants::energy_model == 0 ? "old" : "new (AskDesign)") << std::endl;
    std::cout << "[INFO] Codon multipliers loaded: " << codon_multipliers.size() << std::endl;
    normalize(codon_multipliers);

    double check = 0.0;
    for (const auto &[codon, val] : codon_multipliers)
    {
        std::cout << codon << " → " << val << '\n';
        check += val;
    }
    std::cout << "Сумма после нормировки: " << check << '\n'; // Будет ≈ 1.0
    file.close();
}
int get_or_create_state(const std::vector<bool> &next_mask, const std::vector<int> &not_now_pairs,
                        const std::shared_ptr<heliset> &hs, const std::shared_ptr<pairset> &ps)
{
    // 1. Быстро создаем ключ из маски (без аллокации — tls буфер)
    const StateKey &key_ref = make_state_key_tl(next_mask);

    // 2. Ищем в кэше состояний
    auto it = state_map.find(key_ref);
    if (it != state_map.end())
    {
        return it->second; // Нашли! Возвращаем индекс существующего объекта
    }

    // Промах: конструирование foldings ниже внутри вызовет get_state_energy
    // -> make_state_key_tl и перезапишет буфер — копируем ключ заранее.
    StateKey key = key_ref;

    // 3. Только если НЕ нашли, создаем новый тяжелый объект
    auto new_f = std::make_shared<foldings>(next_mask, hs, ps);

    // Инициализируем его внутренние данные
    // new_f->compute_occupied_positions((int)main_sequence.length(), ps);
    new_f->generate_perehods_with_pairs();
    new_f->make_now_perehods_with_pairs(not_now_pairs);

    // 4. Сохраняем новый объект в глобальный список
    int new_idx = (int)foldings_list.size();
    foldings_list.push_back(new_f);
    state_map[key] = new_idx;

    // Энергия этого состояния уже посчитана в конструкторе —
    // кладём в общий кэш, чтобы соседние состояния (и другие потоки)
    // не пересчитывали её заново
    energy_cache_shared.insert(key, new_f->folding_energy);

    return new_idx;
}
// ============================================================================
// Слияние пространства состояний потока в общий список.
// Вызывается один раз на поток в конце параллельной секции, строго
// внутри #pragma omp critical. Энергии/структуры у одинаковых масок
// идентичны (детерминированы), поэтому достаточно сложить time_graph
// (накопленное время пребывания) и livetime.
// ============================================================================
void merge_thread_foldings()
{
    // Диагностика потокового footprint: сколько уникальных состояний и петель
    // накопил этот поток. Вызывается внутри critical — вывод не перемешается.
#ifdef _OPENMP
    std::cout << "[thread " << omp_get_thread_num() << "]"
              << " состояний foldings_list: " << foldings_list.size()
              << ", loops_list: " << loops_list.size() << "\n";
#endif
    for (auto &f : foldings_list)
    {
        StateKey key = make_state_key(f->exists_pairs);
        auto it = merged_state_map.find(key);

        if (it == merged_state_map.end())
        {
            int idx = static_cast<int>(merged_foldings_list.size());
            merged_state_map[key] = idx;
            merged_foldings_list.push_back(f);
        }
        else
        {
            auto &dst = merged_foldings_list[it->second];
            size_t n = std::min(dst->time_graph.size(), f->time_graph.size());
            for (size_t j = 0; j < n; ++j)
                dst->time_graph[j] += f->time_graph[j];
            dst->livetime += f->livetime;
        }
    }
}

// ============================================================================
// Статистика общих шардированных кэшей: размеры, грубая оценка памяти,
// hit-rate. Оценка памяти: на запись unordered_map в libstdc++ уходит
// ~56 байт узла (next-указатель + хэш + pair<const K,V>) + доля bucket'ов
// (~16 б) + куча ключа (8 б * слово) + куча значения (для vector<bool>).
// Цифры ориентировочные — нужен порядок величин для сравнения с размером LLC.
// ============================================================================
void print_cache_stats()
{
    size_t e_entries = energy_cache_shared.size();
    size_t h_entries = helix_cache_shared.size();
    size_t key_words = energy_cache_shared.key_words_sample();
    if (key_words == 0)
        key_words = helix_cache_shared.key_words_sample();

    size_t key_heap = key_words * 8;
    double e_mb = e_entries * (56.0 + 16.0 + key_heap + 8.0) / (1024.0 * 1024.0);
    // vector<bool> значение: бит на спираль; берём оценку 8 бит (1 байт) мин.
    double h_mb = h_entries * (56.0 + 16.0 + key_heap + 16.0) / (1024.0 * 1024.0);

    uint64_t e_hits = energy_cache_shared.hits_total();
    uint64_t e_miss = energy_cache_shared.misses_total();
    uint64_t h_hits = helix_cache_shared.hits_total();
    uint64_t h_miss = helix_cache_shared.misses_total();

    auto rate = [](uint64_t h, uint64_t m) -> double {
        return (h + m) > 0 ? 100.0 * h / (h + m) : 0.0;
    };

    std::cout << "\n=== Общие кэши (один экземпляр на все потоки) ===\n"
              << "energy_cache: " << e_entries << " записей, ~" << e_mb << " МБ"
              << ", hit-rate = " << rate(e_hits, e_miss) << "%"
              << " (hits = " << e_hits << ", misses = " << e_miss << ")\n"
              << "helix_cache:  " << h_entries << " записей, ~" << h_mb << " МБ"
              << ", hit-rate = " << rate(h_hits, h_miss) << "%"
              << " (hits = " << h_hits << ", misses = " << h_miss << ")\n"
              << "Сравнивай суммарные МБ с размером LLC процессора "
                 "(i5-12500H: 18 МБ, i5-4460: 6 МБ)\n";
}
