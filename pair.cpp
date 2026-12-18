// Нуклеотидная пара с координатами в исходной цепи.
#include "pair.hpp"

namespace Kinetics
{

/// Сохраняет координаты и сообщает о нарушении порядка позиций.
pair::pair(int A1, int B1) : B(B1), A(A1)
{

    if (A >= B)
        std::cout << "Ошибка в образовании пары. А = " << A << " B = " << B << "\n";
}

/// Проверяет доступность обеих позиций при текущей длине цепи.
bool pair::check_pair(int cur_length)
{
    return A <= cur_length && B <= cur_length;
}
}
