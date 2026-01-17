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
int approxim(std::vector<Point> data, int number);