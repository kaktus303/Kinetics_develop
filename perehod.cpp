#include <memory>
#include "folding.hpp"
#include "perehod.hpp"

perehod::perehod(int idx, bool form, double k) : target_index(idx), is_forming(form), constant(k) {}
