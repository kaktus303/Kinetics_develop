// Аппроксимация временной зависимости вероятности состояния.
#include <iostream>
#include <vector>
#include <cmath>
#include <iomanip>

class Point
{
  public:
    double t;
    double p;

    Point(double x, double y);
};
double approxim(std::vector<Point> data);
double get_approxim(int n);
double get_stacionar(int n);
