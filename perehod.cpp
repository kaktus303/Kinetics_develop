#pragma once
#include <memory>
#include "folding.hpp"
#include "perehod.hpp"

perehod::perehod(std::shared_ptr<foldings> f, double c)
    : structure(std::move(f)), constant(c)
{
    if (structure)
    {
        structure->down_loop.clear();
        structure->up_loop.clear();
    }
}
perehod::perehod(const perehod &p)
    : structure(p.structure),
    constant(p.constant)
{}
perehod::perehod(perehod& p) {
    structure = p.structure;
    constant = p.constant;
}

