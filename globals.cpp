// globals.cpp
#include "globals.hpp"
// Здесь создаём сам объект
std::map<std::vector<int>, std::shared_ptr<loop>> loops_list;
std::vector<std::shared_ptr<foldings>> foldings_list;
std::unordered_map<std::vector<bool>, int, VectorBoolHash> map;
std::string main_sequence;
double Teta;
int M;
int graph_step;
int get_index(std::shared_ptr<foldings> f, int cur_length) {
        auto it = map.find(f->exists);

        if (it != map.end()) {
            return it->second;   // уже существует
        }
        f->generate_perehods(cur_length);
        f->checked = true;
        int idx = foldings_list.size();
        foldings_list.push_back(f);
        map[f->exists] = idx;

        return idx;
    }
