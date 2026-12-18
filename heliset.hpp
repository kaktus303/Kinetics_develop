// Каталоги допустимых пар и спиралей для заданной последовательности.
#pragma once
#include <vector>
#include <string>
#include <memory>
#include <algorithm>
#include <cstdint>
#include "helix.hpp"
#include "pair.hpp"
#include "globals.hpp"
class helix;
class pairset
{
  public:
    std::vector<std::shared_ptr<Kinetics::pair>> pairs;
    // int8_t вместо int: значения только -1/0/1, минус 4x памяти,
    // строки матрицы лучше помещаются в кэш (горячие циклы совместимости)
    std::vector<std::vector<int8_t>> Compatible;
    int pairset_size;

    pairset();
    std::vector<std::vector<int>> potentialy_neibors;
    std::vector<std::vector<int>> chained_pairs;
    std::shared_ptr<Kinetics::pair> get(int i);
};
class heliset
{
  public:
    // int8_t вместо int: значения только -1/0/1
    std::vector<std::vector<int8_t>> Compatible;
    std::vector<std::vector<int>> bind_pairs;
    int heliset_size = 0;

    std::vector<std::shared_ptr<helix>> helices;
    heliset(const std::string s, int /* all_subhelices */);
    heliset(const std::string s);

    void add_helix(int A, int B, int C, int D, const std::string &seq);
    std::string reverse(const std::string &s);
    int isCompatible(std::shared_ptr<helix> a, std::shared_ptr<helix> b);
    void sort();

    std::shared_ptr<helix> get(int index);
    size_t size() const;
    std::shared_ptr<helix> operator[](int index);
};
