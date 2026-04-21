#include <memory>
#include "folding.hpp"
#include "perehod.hpp"

perehod::perehod(int idx, bool form, double k) : target_index(idx), is_forming(form), constant(k) {}
perehod::perehod(const perehod &p) : target_index(p.target_index), is_forming(p.is_forming), constant(p.constant) {}
perehod::perehod(perehod &p) : target_index(p.target_index), is_forming(p.is_forming), constant(p.constant) {}
