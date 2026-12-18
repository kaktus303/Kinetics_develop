// Аппроксимация временной зависимости вероятности состояния.
#include "approxim.hpp"
#include "globals.hpp"
#include <fstream>

/// Сохраняет время и вероятность одного наблюдения.
Point::Point(double x, double y)
{
    t = x;
    p = y;
}

/// Вычисляет нормированный больцмановский вес состояния.
double get_stacionar(int n)
{

    double opt_folding_energy = exp(-(foldings_list[n]->folding_energy) / RT);
    double sum = 0.0;
    for (int i = 0; i < foldings_list.size(); ++i)
    {
        sum += exp(-(foldings_list[i]->folding_energy) / RT);
    }
    return opt_folding_energy / sum;
}

/// Готовит точки временного ряда для подбора параметров.
double get_approxim(int n)
{
    std::vector<Point> points;
    for (int i = 0; i < graph_step; ++i)
    {
        points.push_back(Point((Teta / graph_step) * i, foldings_list[n]->time_graph[i]));
    }
    return approxim(points);
}

/// Подбирает параметры кривой L·(1−exp(k·t)) и возвращает предельную вероятность L.
double approxim(const std::vector<Point> data)
{
    // Защита от пустых данных или недостаточного количества точек
    if (data.size() < 2)
    {
        std::cerr << "Error: Not enough data points." << std::endl;
        return 0.0;
    }

    // 1. Начальное приближение (Initial Guess)
    // L берем с запасом от максимума, k вычисляем по предпоследней точке
    double L = data.back().p * 1.5;
    if (std::abs(L) < 1e-9)
        L = 1.0; // Защита от нулевых данных

    double ratio = data[data.size() - 2].p / L;
    // Ограничиваем ratio, чтобы log не выдал NaN
    ratio = std::clamp(ratio, 0.001, 0.999);
    double k = std::log(1.0 - ratio) / data[data.size() - 2].t;

    // Параметры алгоритма
    double lambda = 0.01; // Параметр демпфирования
    int max_iterations = 150;
    double tolerance = 1e-9;

    // Вспомогательная лямбда для расчета ошибки (MSE)
    auto calculate_mse = [&](double cur_k, double cur_L) {
        double sum_sq_error = 0;
        for (const auto &pt : data)
        {
            double model_val = cur_L * (1.0 - std::exp(cur_k * pt.t));
            double err = pt.p - model_val;
            sum_sq_error += err * err;
        }
        return sum_sq_error / data.size();
    };

    double current_mse = calculate_mse(k, L);

    // 2. Основной цикл оптимизации
    for (int iter = 0; iter < max_iterations; ++iter)
    {
        double a11 = 0, a12 = 0, a22 = 0;
        double b1 = 0, b2 = 0;

        for (const auto &pt : data)
        {
            double exp_kt = std::exp(k * pt.t);

            // Частные производные:
            // df/dk = -L * t * exp(kt)
            // df/dL = 1 - exp(kt)
            double df_dk = -L * pt.t * exp_kt;
            double df_dL = 1.0 - exp_kt;

            double r = pt.p - (L * (1.0 - exp_kt));

            // Матрица J^T * J
            a11 += df_dk * df_dk;
            a12 += df_dk * df_dL;
            a22 += df_dL * df_dL;

            // Вектор правой части J^T * r
            b1 += df_dk * r;
            b2 += df_dL * r;
        }

        // Применяем демпфирование Левенберга (добавка к диагонали)
        double a11_d = a11 * (1.0 + lambda);
        double a22_d = a22 * (1.0 + lambda);

        // Решение системы 2x2 методом Крамера
        double det = a11_d * a22_d - a12 * a12;

        if (std::abs(det) < 1e-22)
        {
            lambda *= 10.0; // Пробуем увеличить демпфирование, если матрица вырождена
            continue;
        }

        double delta_k = (b1 * a22_d - b2 * a12) / det;
        double delta_L = (a11_d * b2 - b1 * a12) / det;

        // Проверяем, улучшает ли этот шаг результат
        double next_k = k + delta_k;
        double next_L = L + delta_L;
        double next_mse = calculate_mse(next_k, next_L);

        if (next_mse < current_mse)
        {
            // Успех: ошибка уменьшилась
            if (std::abs(delta_k) < tolerance && std::abs(delta_L) < tolerance)
            {
                k = next_k;
                L = next_L;
                break;
            }
            lambda /= 10.0;
            k = next_k;
            L = next_L;
            current_mse = next_mse;
        }
        else
        {
            // Неудача: увеличиваем демпфирование и остаемся на месте
            lambda *= 10.0;
        }
    }

    // 3. Вывод и сохранение результатов
    std::cout << std::fixed << std::setprecision(6);
    std::cout << "--- Approximation Results ---" << "\n";
    std::cout << "Optimized L: " << L << "\n";
    std::cout << "Optimized k: " << k << "\n";

    std::ofstream file("run_info.txt", std::ios::app);
    if (file.is_open())
    {
        file << "\nL=" << L << "\nK=" << k << "\nMSE=" << current_mse << "\n";
        file.close();
        std::cout << "File 'run_info.txt' updated." << std::endl;
    }
    else
    {
        std::cerr << "File error: could not open run_info.txt" << std::endl;
    }

    return L;
}
