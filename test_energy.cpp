// Регрессионные проверки энергий на заданных структурах РНК.
// ============================================================================
//  Тест энергетических моделей (обеих: energy_model = 1 и 0).
//
//  НОВАЯ модель (AskDesign): сверяется с независимым эталоном, написанным
//  напрямую по energy.c / rnaunit.c (AskDesign). Эталон (функции ref_*)
//  написан отдельно от основного кода и работает со списком спиралей
//  (A,B,C,D) напрямую — как их CalcEnergy/GraEner.
//
//  СТАРАЯ модель: сверяется с историческими числами исходной программы,
//  измеренными отдельным бинарём, собранным из исходников до переделки
//  (юнит gc/cg = -2000, T1 = +1600, T3 = +5300 и т.д.).
//
//  Пользовательский путь: heliset -> foldings(exists) -> loops_add ->
//  energy_calculation — то есть продакшен-механизм целиком.
//
//  Единицы: кал/моль, стабилизирующая энергия < 0.
//  Сборка (из папки проекта):
//    g++ -std=c++17 -O2 -o test_energy test_energy.cpp globals.cpp pair.cpp \
//        helix.cpp heliset.cpp energy_calculations.cpp folding.cpp \
//        generate_perehod.cpp perehod.cpp -fopenmp
// ============================================================================
#include <iostream>
#include <iomanip>
#include <cmath>
#include <string>
#include <vector>
#include <algorithm>
#include <memory>
#include "heliset.hpp"
#include "folding.hpp"
#include "globals.hpp"
#include "constants.h"

using namespace GlobalConstants;

// ---------------------------------------------------------------------------
//  ЭТАЛОН: независимая реализация модели AskDesign (в "гейнах" 0.1 ккал/моль,
//  как у них; в кал/моль переводится в конце умножением на -100)
// ---------------------------------------------------------------------------
struct RH
{
    int A, B, C, D;
};

/// Кодирует основание для эталонных таблиц.
static int rsc(char c)
{
    return c == 'a' ? 0 : c == 'c' ? 1 : c == 'g' ? 2 : 3;
}

/// Определяет строку таблицы для пары.
static int ref_off(char l, char r)
{
    if (l == 'a' && r == 'u')
        return 0;
    if (l == 'c' && r == 'g')
        return 1;
    if (l == 'u' && r == 'g')
        return 2;
    if (l == 'g' && r == 'u')
        return 3;
    if (l == 'u' && r == 'a')
        return 4;
    if (l == 'g' && r == 'c')
        return 5;
    return -1;
}

// Стекинг двух пар (как StackEnergy + FreeEnergy): 5'-a1 a2-3' / 3'-r1 r2-5'

/// Возвращает табличный вклад соседних пар.
static int ref_stack(const std::string &s, int a1, int r1, int a2, int r2)
{
    int o = ref_off(s[a1], s[r1]);
    int i = ref_off(s[a2], s[r2]);
    if (o < 0 || i < 0)
        return 0;
    return FreeEnergy[6 * o + i];
}

// Энергия спирали (как HelCalc): стекинг каждой следующей пары на предыдущую

/// Суммирует стекинг вдоль тестовой спирали.
static int ref_helix_gain(const std::string &s, const RH &h)
{
    int g = 0;
    for (int k = 0; k + 1 < h.B - h.A + 1; ++k)
        g += ref_stack(s, h.A + k, h.D - k, h.A + k + 1, h.D - k - 1);
    return g;
}

/// Вычисляет эталонный вклад длины шпильки.
static int ref_hairpin_gain(int l)
{
    if (l < 10)
        return -harpi_G[l];
    return -(int)(10. * RTN * Stock * log((double)l / 9.)) - 58;
}

/// Вычисляет эталонный вклад выпячивания.
static int ref_bulge_gain(int l)
{
    if (l <= 5)
        return -bulge_G[l];
    return -(int)(10. * RTN * Stock * log((double)l / 5.)) - 48;
}

/// Вычисляет эталонный вклад внутренней петли.
static int ref_inter_gain(int l)
{
    if (l <= 6)
        return -inter_G[l];
    return -(int)(10. * RTN * Stock * log((double)l / 6.)) - 57;
}

/// Вычисляет эталонный штраф асимметрии.
static int ref_dop_gain(int n_min, int n_max)
{
    const int fun[4] = {4, 3, 2, 1};
    int ind = std::min(60, n_max - n_min);
    int num = std::min(3, n_min - 1);
    return -std::min(30, ind * fun[num]);
}

/// Находит внутренний мисматч.
static int ref_in_mm(const std::string &s, const RH &h)
{
    return MismatchGain[rsc(s[h.B])][rsc(s[h.C])][rsc(s[h.B + 1])][rsc(s[h.C - 1])];
}

/// Находит внешний мисматч.
static int ref_out_mm(const std::string &s, const RH &h)
{
    if (h.A == 0 || h.D == (int)s.size() - 1)
        return 0;
    return MismatchGain[rsc(s[h.D])][rsc(s[h.A])][rsc(s[h.D + 1])][rsc(s[h.A - 1])];
}

/// Проверяет внутренний конец 3′.
static int ref_in3(const std::string &s, const RH &h)
{
    return Dangl_3_EndGain[rsc(s[h.B])][rsc(s[h.C])][rsc(s[h.B + 1])];
}

/// Проверяет внутренний конец 5′.
static int ref_in5(const std::string &s, const RH &h)
{
    return Dangl_5_EndGain[rsc(s[h.C])][rsc(s[h.B])][rsc(s[h.C - 1])];
}

/// Проверяет внешний конец 3′.
static int ref_out3(const std::string &s, const RH &h)
{
    if (h.D == (int)s.size() - 1)
        return 0;
    return Dangl_3_EndGain[rsc(s[h.D])][rsc(s[h.A])][rsc(s[h.D + 1])];
}

/// Проверяет внешний конец 5′.
static int ref_out5(const std::string &s, const RH &h)
{
    if (h.A == 0)
        return 0;
    return Dangl_5_EndGain[rsc(s[h.A])][rsc(s[h.D])][rsc(s[h.A - 1])];
}

/// Определяет бонус тетрапетли.
static int ref_tetra(const std::string &s, const RH &h)
{
    static const char *tt[8] = {"uucg", "gaaa", "gcaa", "gaga", "guga", "ggaa", "uacg", "gcga"};
    if (h.C - h.B - 1 != 4)
        return 0;
    std::string x = s.substr(h.B + 1, 4);
    for (auto t : tt)
        if (x == t)
            return 20;
    return 0;
}

/// Вычисляет вклад оснований между ветвями.
static int ref_branch_mm(const std::string &s, int g1, int g2, const RH &h, bool firstcall, bool &used)
{
    if (firstcall)
        used = false;
    if (g1 == 0)
    {
        if (g2 == 0)
        {
            used = true;
            return 0;
        }
        if (g2 == 1)
        {
            used = true;
            return ref_out3(s, h);
        }
        used = false;
        return ref_out3(s, h);
    }
    if (g1 == 1)
    {
        if (g2 == 0)
        {
            if (used)
                return 0;
            used = true;
            return ref_out5(s, h);
        }
        if (g2 == 1)
        {
            if (used)
                return ref_out3(s, h);
            used = true;
            return ref_out_mm(s, h);
        }
        if (used)
        {
            used = false;
            return ref_out3(s, h);
        }
        used = false;
        return ref_out_mm(s, h);
    }
    if (g2 == 0)
    {
        used = true;
        return ref_out5(s, h);
    }
    if (g2 == 1)
    {
        used = true;
        return ref_out_mm(s, h);
    }
    used = false;
    return ref_out_mm(s, h);
}

/// Учитывает замыкающую пару мультипетли.
static int ref_root_mm(const std::string &s, int g_first, int g_last, const RH &h)
{
    if (g_last <= 1)
    {
        if (g_first <= 1)
            return 0;
        return ref_in3(s, h);
    }
    if (g_first <= 1)
        return ref_in5(s, h);
    return ref_in_mm(s, h);
}

// Рекурсивная энергия узла (как GraEner): спираль + петля + поддеревья

/// Вычисляет вклад узла по его дочерним спиралям.
static int ref_node_gain(const std::string &s, const std::vector<RH> &hs, int idx,
                         const std::vector<std::vector<int>> &children)
{
    const RH &h = hs[idx];
    int g = ref_helix_gain(s, h);
    const auto &ch = children[idx];

    if (ch.empty())
    {
        // шпилька
        int l = h.C - h.B - 1;
        g += ref_hairpin_gain(l);
        if (l > 3)
            g += ref_in_mm(s, h);
        g += ref_tetra(s, h);
        return g;
    }
    if (ch.size() == 1)
    {
        // выпячивание / внутренняя петля
        const RH &c = hs[ch[0]];
        int l = c.A - h.B - 1;
        int r = h.C - c.D - 1;
        if (l < 0)
            l = 0;
        if (r < 0)
            r = 0;
        int n_min = std::min(l, r), n_max = std::max(l, r);
        if (n_min == 0)
        {
            if (n_max > 1)
                g += ref_bulge_gain(n_max);
            else if (n_max == 1)
                g += -bulge_G[1] + ref_stack(s, h.B, h.C, c.A, c.D);
            else
                g += ref_stack(s, h.B, h.C, c.A, c.D); // коаксиальный стекинг
        }
        else
            g += ref_inter_gain(l + r) + ref_dop_gain(n_min, n_max) + ref_in_mm(s, h) + ref_out_mm(s, c);
        g += ref_node_gain(s, hs, ch[0], children);
        return g;
    }
    // мультипетля
    int n = (int)ch.size();
    std::vector<int> gap(n + 1);
    gap[0] = hs[ch[0]].A - h.B - 1;
    for (int i = 1; i < n; ++i)
        gap[i] = hs[ch[i]].A - hs[ch[i - 1]].D - 1;
    gap[n] = h.C - hs[ch[n - 1]].D - 1;
    for (int &x : gap)
        if (x < 0)
            x = 0;
    int mloop = 0;
    for (int x : gap)
        mloop += x;
    g += multiloop_penalty_multiplier * (-46 - 4 * mloop - (n + 1));
    bool used = false;
    for (int i = 0; i < n; ++i)
    {
        bool firstcall = (i == 0 || i == n - 1);
        g += ref_branch_mm(s, gap[i], gap[i + 1], hs[ch[i]], firstcall, used);
        g += ref_node_gain(s, hs, ch[i], children);
    }
    g += ref_root_mm(s, gap[0], gap[n], h);
    return g;
}

// Полная эталонная энергия структуры (кал/моль, знак "энергия")

/// Формирует эталонную энергию из координат спиралей.
static double ref_structure_energy(const std::string &s, const std::vector<RH> &hs)
{
    int n = (int)hs.size();
    std::vector<std::vector<int>> children(n);
    std::vector<int> parent(n, -1);
    for (int i = 0; i < n; ++i)
    {
        int best = -1;
        for (int j = 0; j < n; ++j)
        {
            if (i == j)
                continue;
            // i вложена в j: A_i > B_j и D_i < C_j
            if (hs[i].A > hs[j].B && hs[i].D < hs[j].C)
            {
                if (best == -1 || (hs[j].C - hs[j].B) < (hs[best].C - hs[best].B))
                    best = j;
            }
        }
        parent[i] = best;
        if (best >= 0)
            children[best].push_back(i);
    }
    for (auto &c : children)
        std::sort(c.begin(), c.end(), [&](int a, int b) { return hs[a].A < hs[b].A; });

    int g = 0;
    for (int i = 0; i < n; ++i)
        if (parent[i] == -1)
            g += ref_node_gain(s, hs, i, children);
    return -100.0 * g;
}

// ---------------------------------------------------------------------------
//  ПОЛЬЗОВАТЕЛЬСКИЙ ПУТЬ: heliset + foldings
// ---------------------------------------------------------------------------

/// Ищет спираль с заданными границами в каталоге.
static int find_helix(std::shared_ptr<heliset> hs, int A, int B, int C, int D)
{
    for (int i = 0; i < hs->heliset_size; ++i)
    {
        auto h = hs->get(i);
        if (h->A == A && h->B == B && h->C == C && h->D == D)
            return i;
    }
    return -1;
}

static int g_failed = 0;

// expected_old — значение энергии структуры в СТАРОЙ модели, измеренное
// на исходном коде (бинарь old_check из исходников до переделки).

/// Сравнивает результат симулятора с ожидаемой энергией.
static void run_case(const char *name, const std::string &seq, const std::vector<RH> &struct_helices,
                     double expected_old)
{
    main_sequence = seq;
    // Кэши зависят от модели энергии — чистим между случаями и между
    // переключениями модели!
    loops_list.clear();
    energy_cache_shared.clear();
    helix_cache_shared.clear();

    auto hs = std::make_shared<heliset>(seq);
    std::vector<bool> mask(hs->heliset_size, false);
    bool ok = true;
    for (const RH &rh : struct_helices)
    {
        int idx = find_helix(hs, rh.A, rh.B, rh.C, rh.D);
        if (idx < 0)
        {
            std::cout << "  [ОШИБКА] спираль (" << rh.A << "," << rh.B << "," << rh.C << "," << rh.D
                      << ") не найдена в heliset\n";
            ok = false;
        }
        else
            mask[idx] = true;
    }
    if (!ok)
    {
        g_failed++;
        return;
    }

    foldings f(mask, hs);
    double user_e = f.folding_energy;
    // Новая модель — сверяем с независимой эталонной реализацией AskDesign;
    // старая — с историческими числами исходной программы.
    double ref_e = (energy_model == 0) ? expected_old : ref_structure_energy(seq, struct_helices);

    bool pass = std::fabs(user_e - ref_e) < 1e-6;
    if (!pass)
        g_failed++;
    std::cout << (pass ? "  [OK]  " : "  [РАСХОЖДЕНИЕ] ") << name << "  программа = " << std::setw(10) << user_e
              << "   эталон = " << std::setw(10) << ref_e << " кал/моль\n";
}

// Собрать последовательность: fill 'a', пары заданы списком
struct PL
{
    int i, j;
    char li, lj;
};

/// Собирает последовательность для заданной геометрии спиралей.
static std::string build_seq(int L, std::vector<PL> pairs, std::vector<std::pair<int, char>> overrides = {})
{
    std::string s(L, 'a');
    for (auto &p : pairs)
    {
        s[p.i] = p.li;
        s[p.j] = p.lj;
    }
    for (auto &o : overrides)
        s[o.first] = o.second;
    return s;
}

// Прогон всех тестов для текущего значения energy_model.
// Для energy_model == 1 эталон — независимая реализация AskDesign;
// для energy_model == 0 — исторические числа исходной программы
// (измерены бинарём old_check, собранным из исходников до переделки).

/// Проверяет характерные конфигурации петель и стеков.
static void run_all_cases()
{
    // Ожидаемые значения юнит-проверок стекинга: {gc/cg, gu/ug}
    const double exp_gc = (energy_model == 0) ? -2000.0 : -3400.0;
    const double exp_gu = (energy_model == 0) ? 600.0 : -500.0;

    // --- Юнит-проверки стекинга напрямую ---
    {
        helix h(0, 1, 4, 5, "gcuugc"); // пары (0,5) g-c, (1,4) c-g
        std::cout << (std::fabs(h.energy - exp_gc) < 1e-9 ? "  [OK]  " : "  [РАСХОЖДЕНИЕ] ")
                  << "юнит: стекинг gc/cg = " << h.energy << " (ожидается " << exp_gc << ")\n";
        if (std::fabs(h.energy - exp_gc) > 1e-9)
            g_failed++;

        helix h2(0, 1, 4, 5, "guuugu"); // пары (0,5) g-u, (1,4) u-g
        std::cout << (std::fabs(h2.energy - exp_gu) < 1e-9 ? "  [OK]  " : "  [РАСХОЖДЕНИЕ] ")
                  << "юнит: стекинг gu/ug = " << h2.energy << " (ожидается " << exp_gu << ")\n";
        if (std::fabs(h2.energy - exp_gu) > 1e-9)
            g_failed++;
    }

    // T1: одиночная шпилька, петля 6 нт
    run_case("T1 шпилька l=6      ", build_seq(18, {{3, 14, 'c', 'g'}, {4, 13, 'g', 'c'}, {5, 12, 'c', 'g'}}),
             {{3, 5, 12, 14}}, 1600.0);

    // T2: тетралуп GAAA (в новой модели бонус -2.0 ккал)
    run_case("T2 тетралуп gaaa    ",
             build_seq(16, {{3, 12, 'g', 'c'}, {4, 11, 'c', 'g'}, {5, 10, 'g', 'c'}},
                       {{6, 'g'}, {7, 'a'}, {8, 'a'}, {9, 'a'}}),
             {{3, 5, 10, 12}}, 1700.0);

    // T3: симметричная внутренняя петля 2+2
    run_case("T3 внутренняя 2+2   ",
             build_seq(25, {{2, 22, 'c', 'g'},
                            {3, 21, 'g', 'c'},
                            {4, 20, 'c', 'g'},
                            {7, 17, 'c', 'g'},
                            {8, 16, 'g', 'c'},
                            {9, 15, 'c', 'g'}}),
             {{2, 4, 20, 22}, {7, 9, 15, 17}}, 5300.0);

    // T4: асимметричная внутренняя петля 1+3 (в новой модели штраф асимметрии)
    run_case("T4 внутренняя 1+3   ",
             build_seq(24, {{2, 21, 'c', 'g'},
                            {3, 20, 'g', 'c'},
                            {4, 19, 'c', 'g'},
                            {6, 15, 'c', 'g'},
                            {7, 14, 'g', 'c'},
                            {8, 13, 'c', 'g'}}),
             {{2, 4, 19, 21}, {6, 8, 13, 15}}, 5900.0);

    // T5: выпячивание 3 нт
    run_case("T5 выпячивание 3    ",
             build_seq(23, {{2, 20, 'c', 'g'},
                            {3, 19, 'g', 'c'},
                            {4, 18, 'c', 'g'},
                            {8, 17, 'c', 'g'},
                            {9, 16, 'g', 'c'},
                            {10, 15, 'c', 'g'}}),
             {{2, 4, 18, 20}, {8, 10, 15, 17}}, 4900.0);

    // T6: выпячивание 1 нт (в новой модели сохранение стекинга)
    run_case("T6 выпячивание 1    ",
             build_seq(22, {{2, 19, 'c', 'g'},
                            {3, 18, 'g', 'c'},
                            {4, 17, 'c', 'g'},
                            {6, 16, 'g', 'c'},
                            {7, 15, 'c', 'g'},
                            {8, 14, 'g', 'c'}}),
             {{2, 4, 17, 19}, {6, 8, 14, 16}}, 8400.0);

    // T7: коаксиальный стекинг (петля 0+0). Через foldings не собрать:
    // heliset склеивает непрерывный стек в одну длинную спираль.
    // Поэтому добавляем две спирали вручную и проверяем loop::energy_calculation.
    {
        std::string seq = build_seq(21, {{2, 18, 'c', 'g'},
                                         {3, 17, 'g', 'c'},
                                         {4, 16, 'c', 'g'},
                                         {5, 15, 'g', 'c'},
                                         {6, 14, 'c', 'g'},
                                         {7, 13, 'g', 'c'}});
        main_sequence = seq;
        loops_list.clear();
        energy_cache_shared.clear();
        helix_cache_shared.clear();
        auto hs = std::make_shared<heliset>(seq);
        int base = hs->heliset_size;
        hs->add_helix(2, 4, 16, 18, seq);
        hs->add_helix(5, 7, 13, 15, seq);
        auto lp = std::make_shared<loop>(base, std::vector<int>{base + 1}, hs);
        double user_e = lp->energy;
        double ref_e = (energy_model == 0) ? 13000.0                                // старая модель (old_check)
                                           : -100.0 * ref_stack(seq, 4, 16, 5, 15); // чистый стекинг
        bool pass = std::fabs(user_e - ref_e) < 1e-6;
        if (!pass)
            g_failed++;
        std::cout << (pass ? "  [OK]  " : "  [РАСХОЖДЕНИЕ] ") << "T7 стекинг 0+0       программа = " << std::setw(10)
                  << user_e << "   эталон = " << std::setw(10) << ref_e << " кал/моль\n";
    }

    // T8: мультипетля, 2 ветви
    run_case("T8 мультипетля 2    ",
             build_seq(35, {{2, 32, 'c', 'g'},
                            {3, 31, 'g', 'c'},
                            {4, 30, 'g', 'c'},
                            {7, 17, 'c', 'g'},
                            {8, 16, 'g', 'c'},
                            {9, 15, 'c', 'g'},
                            {20, 28, 'c', 'g'},
                            {21, 27, 'g', 'c'},
                            {22, 26, 'c', 'g'}}),
             {{2, 4, 30, 32}, {7, 9, 15, 17}, {20, 22, 26, 28}}, 1300.0);

    // T9: мультипетля, 3 ветви, висячие концы
    run_case("T9 мультипетля 3    ",
             build_seq(45, {{2, 42, 'c', 'g'},
                            {3, 41, 'g', 'c'},
                            {4, 40, 'g', 'c'},
                            {6, 14, 'c', 'g'},
                            {7, 13, 'g', 'c'},
                            {8, 12, 'c', 'g'},
                            {15, 23, 'c', 'g'},
                            {16, 22, 'g', 'c'},
                            {17, 21, 'c', 'g'},
                            {25, 33, 'c', 'g'},
                            {26, 32, 'g', 'c'},
                            {27, 31, 'c', 'g'}}),
             {{2, 4, 40, 42}, {6, 8, 12, 14}, {15, 17, 21, 23}, {25, 27, 31, 33}}, -1100.0);
}

/// Выполняет обе серии и возвращает ненулевой код при расхождении.
int main()
{
    graph_step = 10;
    Teta = 5.0;
    M = 1;

    std::cout << std::fixed << std::setprecision(1);

    std::cout << "===== Новая модель (AskDesign / Jaeger-Turner) =====\n";
    energy_model = 1;
    run_all_cases();

    std::cout << "\n===== Старая модель (исходная) =====\n";
    energy_model = 0;
    run_all_cases();

    std::cout << (g_failed == 0 ? "\nВСЕ ТЕСТЫ ПРОШЛИ (обе модели)\n"
                                : "\nЕСТЬ РАСХОЖДЕНИЯ: " + std::to_string(g_failed) + "\n");
    return g_failed == 0 ? 0 : 1;
}
