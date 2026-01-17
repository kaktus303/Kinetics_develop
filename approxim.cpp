#include "approxim.hpp"
#include "globals.hpp"
#include <fstream>
Point::Point(double x, double y)
{
    t = x;
    p = y;
}
// Функция модели: P = L * (1 - exp(k * t))
double model(double t, double k, double L)
{
    return L * (1.0 - std::exp(k * t));
}
double get_stacionar(int n)
{
    //double sum = 0.0;
    // double G_min = foldings_list[0]->folding_energy;
    // for (auto f : foldings_list)
    // {
    //     if (f->folding_energy < G_min)
    //         G_min = f->folding_energy;
    // }
    // for (int i = 0; i < foldings_list.size(); ++i)
    // {
    //     // Теперь в экспоненте всегда будет либо 0, либо отрицательное число
    //     // exp(0) = 1.0, а exp(-отрицательное) < 1.0. Больших чисел больше нет!
    //     sum += exp(-(foldings_list[i]->folding_energy - G_min) / RT);
    // }

    // // 3. Считаем вероятность для первой структуры (или любой другой)
    // double p = exp(-(foldings_list[n]->folding_energy - G_min) / RT) / sum;

    double opt_folding_energy = exp(-(foldings_list[n]->folding_energy) / RT);
    double sum = 0.0;
    for(int i = 0; i < foldings_list.size(); ++i)
    {
        sum += exp(-(foldings_list[i]->folding_energy) / RT);
    }
    std::cout << "\n*******" << opt_folding_energy/sum << "********\n";
    return opt_folding_energy/sum;
}
double get_Bolzman_factor(double n)
{
    return exp(-(foldings_list[n]->folding_energy)/RT);
}
double get_approxim(int n)
{
    std::vector<Point> points;
    for (int i = 0; i < graph_step; ++i)
    {
        points.push_back(Point((Teta / graph_step) * i, foldings_list[n]->time_graph[i]));
    }
    return approxim(points, 0);
}

double approxim(std::vector<Point> data, int number)
{
    // 1. Входные данные (сеточная функция)
    // 2. Начальное приближение
    // Для L: возьмем последнее значение с небольшим запасом
    double L = data.back().p * 1.5;
    // Для k: методом линеаризации по предпоследней точке
    double ratio = data[data.size() - 2].p / L;
    double k = std::log(1.0 - ratio) / data[data.size() - 2].t;

    std::cout << "Initial guess: L = " << L << ", k = " << k << "\n\n";

    int max_iterations = 100;
    double tolerance = 1e-9;

    for (int iter = 0; iter < max_iterations; ++iter)
    {
        // Элементы матрицы нормальных уравнений (J^T * J) - матрица 2x2
        // | a11  a12 |
        // | a21  a22 |
        double a11 = 0, a12 = 0, a22 = 0;
        // Элементы вектора правой части (J^T * r)
        double b1 = 0, b2 = 0;

        for (const auto &pt : data)
        {
            double exp_kt = std::exp(k * pt.t);

            // Частные производные
            double df_dk = -L * pt.t * exp_kt;
            double df_dL = 1.0 - exp_kt;

            // Ошибка (residual)
            double r = pt.p - model(pt.t, k, L);

            // Формируем компоненты J^T * J
            a11 += df_dk * df_dk;
            a12 += df_dk * df_dL;
            a22 += df_dL * df_dL;

            // Формируем компоненты J^T * r
            b1 += df_dk * r;
            b2 += df_dL * r;
        }
        double a21 = a12; // Матрица симметрична

        // Решаем систему 2x2 методом Крамера:
        // (a11)*dk + (a12)*dL = b1
        // (a21)*dk + (a22)*dL = b2
        double det = a11 * a22 - a12 * a21;
        if (std::abs(det) < 1e-18)
            break;

        double delta_k = (b1 * a22 - b2 * a12) / det;
        double delta_L = (a11 * b2 - a21 * b1) / det;

        // Обновляем параметры (в методе Гаусса-Ньютона вычитаем поправку,
        // но здесь знаки в производных подобраны так, что прибавляем)
        k += delta_k;
        L += delta_L;

        if (std::abs(delta_k) < tolerance && std::abs(delta_L) < tolerance)
        {
            std::cout << "Converged at iteration " << iter << "\n";
            break;
        }
    }

    // 3. Результат
    std::cout << std::fixed << std::setprecision(6);
    std::cout << "Optimized L: " << L << std::endl;
    std::cout << "Optimized k: " << k << std::endl;
    std::string filename = "run_info.txt";

    // Открываем файл в режиме добавления (ios::app)
    std::ofstream file;
    file.open(filename, std::ios::app);

    // Проверяем, открылся ли файл
    if (file.is_open())
    {
        file << "\nL = " << L;
        file << "\nK = " << k;

        file.close(); // Всегда закрывайте файл
        std::cout << "Данные успешно добавлены!" << std::endl;
    }
    else
    {
        std::cerr << "Ошибка при открытии файла!" << std::endl;
    }
    std::cout << "\nCheck points:\n";
    // for (const auto& pt : data) {
    //     std::cout << "t: " << pt.t << " P_actual: " << pt.p
    //               << " P_model: " << model(pt.t, k, L) << "\n";
    // }

    return L;
}