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
int k_gr;
// ====================== RIBOSOME ======================
double ribo_speed = 0.0;       // по умолчанию выключена
int ribo_footprint = 3;
int get_index(std::shared_ptr<foldings> f, std::vector<int> not_now_helices)
{
    auto it = map.find(f->exists);

    if (it != map.end())
    {
        return it->second; // уже существует
    }
    f->generate_perehods();
    f->make_now_perehods(not_now_helices);
    f->checked = true;
    int idx = foldings_list.size();
    foldings_list.push_back(f);
    map[f->exists] = idx;

    return idx;
}
int get_index_with_pairs(std::shared_ptr<foldings> f, std::vector<int> not_now_pairs)
{
    auto it = map.find(f->exists_pairs);

    if (it != map.end())
    {
        return it->second; // уже существует
    }
    // std::cout << "Get perehody \n";
    f->generate_perehods_with_pairs();

    f->make_now_perehods_with_pairs(not_now_pairs);
    f->checked = true;
    int idx = foldings_list.size();
    foldings_list.push_back(f);
    map[f->exists_pairs] = idx;

    return idx;
}
