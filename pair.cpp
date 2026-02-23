#include "pair.hpp"

namespace Kinetics {
pair::pair(int A1, int B1) : A(A1),
                             B(B1)
{
    // first = main_sequence[A];
    // second = main_sequence[B];
    if (A >= B)
        std::cout << "Ошибка в образовании пары. А = " << A << " B = " << B << "\n";
}
bool pair::check_pair(int cur_length)
{
return A <= cur_length && B <= cur_length;

}
}