#pragma once
#include <memory>
#include "folding.hpp"

// ╔══════════════════════════════════════════════════════╗
// ║                Класс perehod (Переход)               ║
// ║  Описывает переход из одной структуры folding в другую║
// ║  с определённой константой перехода.                 ║
// ╚══════════════════════════════════════════════════════╝
class foldings;
class perehod
{
public:
    // 🔹 Указатель на структуру foldings, в которую осуществляется переход
    std::shared_ptr<foldings> structure;

    // 🔹 Константа перехода
    double constant = 0.0;
    perehod(std::shared_ptr<foldings> f, double c);
    perehod() = default;
    perehod(const perehod &p);
    perehod(perehod&&) = default;
    perehod(perehod& p);
};
