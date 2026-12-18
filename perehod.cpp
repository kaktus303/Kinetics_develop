// Изменение одной пары и соответствующая константа скорости.
#include <memory>
#include "folding.hpp"
#include "perehod.hpp"

/// Запоминает индекс пары, направление изменения и интенсивность события.
perehod::perehod(int idx, bool form, double k) : target_index(idx), is_forming(form), constant(k)
{
}
