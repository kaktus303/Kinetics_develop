// globals.cpp
#include "globals.hpp"
#include <chrono>
// Здесь создаём сам объект
thread_local std::map<std::vector<int>, std::shared_ptr<loop>> loops_list;
thread_local std::vector<std::shared_ptr<foldings>> foldings_list;
thread_local std::unordered_map<StateKey, int, StateKeyHash, StateKeyEqual> state_map;
thread_local std::unordered_map<StateKey, std::vector<bool>, StateKeyHash, StateKeyEqual> helix_cache;
// Кэш энергий состояний (см. generate_perehod.cpp). При -O2 экономит
// основную часть конструирований временных foldings.
thread_local std::unordered_map<StateKey, double, StateKeyHash, StateKeyEqual> energy_cache;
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
int global_iter = 0;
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
void loadConfig(const std::string &filename)
{
    std::ifstream file(filename);
    if (!file.is_open())
    {
        std::cerr << "[ERROR] Could not open config file: " << filename << std::endl;
        return;
    }

    std::string line;
    while (std::getline(file, line))
    {
        line = trim(line);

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
int get_or_create_state(const std::vector<bool> &next_mask, std::vector<int> not_now_pairs,
                        std::shared_ptr<heliset> hs, std::shared_ptr<pairset> ps)
{
    // 1. Быстро создаем ключ из маски
    StateKey key = make_state_key(next_mask);

    // 2. Ищем в кэше состояний
    auto it = state_map.find(key);
    if (it != state_map.end())
    {
        return it->second; // Нашли! Возвращаем индекс существующего объекта
    }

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
    // кладём в кэш, чтобы соседние состояния не пересчитывали её заново
    energy_cache[key] = new_f->folding_energy;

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
