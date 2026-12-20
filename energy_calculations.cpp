// Энергии спиралей и петель в моделях old, new и turner.
// Правила Turner 2004 и независимые от AskDesign таблицы находятся в turner2004/.
// ============================================================================
//  Энергетическая модель Jaeger–Turner 1988/1989 в редакции AskDesign
//  (energy.c / enrules.h / rnaunit.c, AskDesign v3.0, 1993, мод. Воробьёв 2000).
//
//  Единицы в AskDesign: int в 0.1 ккал/моль, знак "гейн" (стабилизация > 0).
//  Единицы здесь:       double в кал/моль, знак "энергия" (стабилизация < 0).
//  Связь:               E_здесь [кал/моль] = -100 * G_askdesign [0.1 ккал/моль].
//
//  Что перенесено из их модели:
//    - энергия спирали = сумма стекингов ближайших соседей по таблице
//      FreeEnergy[37] (индексация как в StackEnergy, rnaunit.c) — вместо
//      захардкоженных if-цепочек;
//    - отдельные энтропийные таблицы/формулы для шпильки (harpi_G),
//      выпячивания (bulge_G) и внутренней петли (inter_G);
//    - штраф за асимметрию внутренней петли (dop_S_I);
//    - 1-нт выпячивание сохраняет стекинг (HelCalc_stack);
//    - бонус за 8 особых тетралуп (+2.0 ккал/моль);
//    - мультипетля: формула Jaeger (-46 - 4*size - hels) + мисматч-гейны
//      ветвей (BranchMloopMismatchGain) и корня (RootMloopMismatchGain)
//      с учётом висячих концов (Dangl_5/3_EndGain);
//    - правильные индексы терминальных мисматчей (in_mm/out_mm как в FillHel).
//
//  Осознанные отличия от их кода (см. constants.h и комментарии ниже):
//    1) множитель 500 в их Jaeger1989MultiLoopEner не используется
//       (multiloop_penalty_multiplier = 1; поставьте 500 для байт-в-байт
//       совпадения с их бинарником);
//    2) в их GraEner последний BranchMloopMismatchGain мультипетли вызывается
//       для ПРЕДПОСЛЕДНЕЙ ветви (ptr1->hel), а не последней — похоже на баг;
//       здесь каждая ветвь учитывается ровно один раз;
//    3) непрерывный (коаксиальный) стекинг двух спиралей (петля 0+0 нт)
//       учитывается как чистый стекинг без штрафа bulge_G[1] — это совпадает
//       с результатом их модели на объединённой спирали;
//    4) внешняя петля (out_mm/out3/out5 корневых спиралей) — опционально,
//       по умолчанию выключена (use_exterior_energy).
// ============================================================================
#include <string>
#include <cmath>
#include <algorithm>
#include "helix.hpp"
#include "folding.hpp"
#include "heliset.hpp"
#include "globals.hpp"
#include "turner2004/energy.hpp"
#include <cctype>
using namespace GlobalConstants;

// Определена в helix.cpp; в исходном helix.hpp объявления нет,
// поэтому объявляем здесь (сигнатуры совпадают, конфликта не будет).
int seqcode(char c);

// ===================== СТЕКИНГ (спираль) =====================

// Смещение типа пары в таблице FreeEnergy (порядок как в StackEnergy, rnaunit.c):
// A-U -> 0, C-G -> 1, U-G -> 2, G-U -> 3, U-A -> 4, G-C -> 5; -1 если не пара.

/// Возвращает индекс пары в таблице стекинга или −1.
static int pair_offset(char l, char r)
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

// Индекс стекинга в FreeEnergy[37]: внешняя пара (a1,r1), внутренняя (a2,r2):
//      5' ----a1 a2---- 3'
//      3' ----r1 r2---- 5'
// (как StackEnergy: base = 6*offset(внешняя), индекс = base + offset(внутренняя);
//  неканоническая пара -> 36, FreeEnergy[36] = 0)

/// Объединяет индексы внешней и внутренней пар в индекс FreeEnergy.
static int stack_index(char a1, char r1, char a2, char r2)
{
    int o = pair_offset(a1, r1);
    int i = pair_offset(a2, r2);
    if (o < 0 || i < 0)
        return 36;
    return 6 * o + i;
}

// ===================== СТАРАЯ МОДЕЛЬ СПИРАЛИ (исходная, if-цепочки) =====================
// Сохранена для режима energy_model = 0: воспроизводит энергии программы
// до перехода на модель AskDesign (включая прежний порядок вызова в
// конструкторе helix — см. helix.cpp).

/// Воспроизводит исходные правила стекинга модели old.
static double old_helix_energy(const std::string &Left, const std::string &Right)
{
    double en = 0.0;
    std::vector<double> energy_helix_coef(50, 1);
    for (size_t i = 0; i + 1 < Left.length(); ++i)
    {
        char l1 = Left[i];
        char r1 = Right[i];
        char l2 = Left[i + 1];
        char r2 = Right[i + 1];

        if (l1 == 'a' && r1 == 'u')
        {
            if (l2 == 'a' && r2 == 'u')
                en -= 0.9;
            if (l2 == 'u' && r2 == 'a')
                en -= 0.9;
            if (l2 == 'c' && r2 == 'g')
                en -= 2.1;
            if (l2 == 'g' && r2 == 'c')
                en -= 1.7;
            if (l2 == 'u' && r2 == 'g')
                en -= 0.7;
            if (l2 == 'g' && r2 == 'u')
                en -= 0.5;
            continue;
        }

        if (l1 == 'u' && r1 == 'a')
        {
            if (l2 == 'a' && r2 == 'u')
                en -= 1.1;
            if (l2 == 'u' && r2 == 'a')
                en -= 0.9;
            if (l2 == 'c' && r2 == 'g')
                en -= 2.3;
            if (l2 == 'g' && r2 == 'c')
                en -= 1.8;
            if (l2 == 'u' && r2 == 'g')
                en -= 0.5;
            if (l2 == 'g' && r2 == 'u')
                en -= 0.7;
            continue;
        }

        if (l1 == 'g' && r1 == 'c')
        {
            if (l2 == 'a' && r2 == 'u')
                en -= 2.3;
            if (l2 == 'u' && r2 == 'a')
                en -= 2.1;
            if (l2 == 'c' && r2 == 'g')
                en -= 3.4;
            if (l2 == 'g' && r2 == 'c')
                en -= 2.9 * energy_helix_coef[15];
            if (l2 == 'u' && r2 == 'g')
                en -= 1.9 * energy_helix_coef[16];
            if (l2 == 'g' && r2 == 'u')
                en -= 1.9 * energy_helix_coef[17];
            continue;
        }

        if (l1 == 'c' && r1 == 'g')
        {
            if (l2 == 'a' && r2 == 'u')
                en -= 1.8 * energy_helix_coef[18];
            if (l2 == 'u' && r2 == 'a')
                en -= 1.7 * energy_helix_coef[19];
            if (l2 == 'c' && r2 == 'g')
                en -= 2.9 * energy_helix_coef[20];
            if (l2 == 'g' && r2 == 'c')
                en -= 2.0 * energy_helix_coef[21];
            if (l2 == 'u' && r2 == 'g')
                en -= 1.5 * energy_helix_coef[22];
            if (l2 == 'g' && r2 == 'u')
                en -= 1.5 * energy_helix_coef[23];
            continue;
        }

        if (l1 == 'g' && r1 == 'u')
        {
            if (l2 == 'a' && r2 == 'u')
                en -= 0.5 * energy_helix_coef[24];
            if (l2 == 'u' && r2 == 'a')
                en -= 0.7 * energy_helix_coef[25];
            if (l2 == 'c' && r2 == 'g')
                en -= 1.9 * energy_helix_coef[26];
            if (l2 == 'g' && r2 == 'c')
                en -= 1.5 * energy_helix_coef[27];
            if (l2 == 'u' && r2 == 'g')
                en += 0.5 * energy_helix_coef[28];
            if (l2 == 'g' && r2 == 'u')
                en -= 0.5 * energy_helix_coef[29];
            continue;
        }

        if (l1 == 'u' && r1 == 'g')
        {
            if (l2 == 'a' && r2 == 'u')
                en -= 0.7 * energy_helix_coef[30];
            if (l2 == 'u' && r2 == 'a')
                en -= 0.5 * energy_helix_coef[31];
            if (l2 == 'c' && r2 == 'g')
                en -= 1.3 * energy_helix_coef[32];
            if (l2 == 'g' && r2 == 'c')
                en -= 1.5 * energy_helix_coef[33];
            if (l2 == 'u' && r2 == 'g')
                en -= 0.5 * energy_helix_coef[34];
            if (l2 == 'g' && r2 == 'u')
                en += 0.6 * energy_helix_coef[35];
            continue;
        }
    }

    return en * 1000.0; // энергия в кал/моль
}

/// Суммирует энергии соседних пар в выбранной модели.
double helix::energy_calculation(const std::string Left, const std::string Right)
{
    // Режим старой модели — исходные if-цепочки.
    if (energy_model == 0)
        return old_helix_energy(Left, Right);
    if (energy_model == TURNER_2004)
        return Turner2004::calories * Turner2004::stem(Left, Right);

    // Новая модель: сумма стекингов ближайших соседей вдоль спирали
    // (= -100 * HelCalc из AskDesign).
    double en = 0.0;
    for (size_t i = 0; i + 1 < Left.length(); ++i)
        en -= 100.0 * FreeEnergy[stack_index(Left[i], Right[i], Left[i + 1], Right[i + 1])];
    return en; // кал/моль
}

// ===================== ЭНТРОПИИ ПЕТЕЛЬ =====================
// Все функции возвращают "гейн" в единицах AskDesign (0.1 ккал/моль, <= 0),
// как их exp_S_H / exp_S_B / exp_S_I. В энергию петли переводятся умножением
// на -100 в конце.

// Шпилька (C: exp_S_H; формула совпадает с прежней lenght_energy)

/// Возвращает вклад длины шпильки с экстраполяцией для длинных петель.
double lenght_energy(int lenght)
{
    if (lenght < 10)
    {
        return -harpi_G[lenght];
    }
    else
        return -(int)(10. * RTN * Stock * log((double)lenght / 9.)) - 58;
}

// Выпячивание (C: exp_S_B)

/// Вычисляет вклад длины одностороннего выпячивания.
static double bulge_lenght_energy(int lenght)
{
    if (lenght <= 5)
        return -bulge_G[lenght];
    return -(int)(10. * RTN * Stock * log((double)lenght / 5.)) - 48;
}

// Внутренняя петля (C: exp_S_I)

/// Вычисляет вклад суммарной длины внутренней петли.
static double internal_lenght_energy(int lenght)
{
    if (lenght <= 6)
        return -inter_G[lenght];
    return -(int)(10. * RTN * Stock * log((double)lenght / 6.)) - 57;
}

// Штраф за асимметрию внутренней петли (C: dop_S_I)

/// Ограничивает штраф за разность длин сторон внутренней петли.
static double asymmetry_gain(int n_min, int n_max)
{
    int ind = std::min(60, n_max - n_min);
    int num = std::min(3, n_min - 1);
    return -std::min(30, ind * Asymmetry[num]);
}

// ===================== ТЕРМИНАЛЬНЫЕ МИСМАТЧИ / ВИСЯЧИЕ КОНЦЫ =====================
// Индексация строго как в FillHel (rnaunit.c).
// Обозначения спирали: A..B — 5' нить, C..D — 3' нить;
// закрывающие пары: внешняя (A,D), внутренняя (B,C).

/// Находит индекс основания в последовательности для табличного расчёта.
static int nuc(int pos)
{
    return seqcode(main_sequence[pos]);
}

// C: Hel[].in_mm — мисматч со стороны петли (закрывающая пара (B,C) + первые
// нуклеотиды петли B+1 и C-1)

/// Учитывает соседей внутренней пары спирали.
static double in_mm_gain(const helix &h)
{
    return MismatchGain[nuc(h.B)][nuc(h.C)][nuc(h.B + 1)][nuc(h.C - 1)];
}

// C: Hel[].out_mm — мисматч с внешней стороны (пара (A,D) + соседи D+1 и A-1);
// на концах цепи = 0

/// Учитывает соседей внешней пары спирали.
static double out_mm_gain(const helix &h)
{
    if (h.A == 0 || h.D == (int)main_sequence.size() - 1)
        return 0.0;
    return MismatchGain[nuc(h.D)][nuc(h.A)][nuc(h.D + 1)][nuc(h.A - 1)];
}

// C: Hel[].in3 / in5 — висячие концы со стороны петли

/// Возвращает вклад внутреннего висячего основания со стороны 3′.
static double in3_gain(const helix &h)
{
    return Dangl_3_EndGain[nuc(h.B)][nuc(h.C)][nuc(h.B + 1)];
}

/// Возвращает вклад внутреннего висячего основания со стороны 5′.
static double in5_gain(const helix &h)
{
    return Dangl_5_EndGain[nuc(h.C)][nuc(h.B)][nuc(h.C - 1)];
}

// C: Hel[].out3 / out5 — висячие концы с внешней стороны (0 на концах цепи)

/// Возвращает вклад внешнего висячего основания со стороны 3′.
static double out3_gain(const helix &h)
{
    if (h.D == (int)main_sequence.size() - 1)
        return 0.0;
    return Dangl_3_EndGain[nuc(h.D)][nuc(h.A)][nuc(h.D + 1)];
}

/// Возвращает вклад внешнего висячего основания со стороны 5′.
static double out5_gain(const helix &h)
{
    if (h.A == 0)
        return 0.0;
    return Dangl_5_EndGain[nuc(h.A)][nuc(h.D)][nuc(h.A - 1)];
}

// C: бонус за 8 особых тетралуп (FillHel): +20 (0.1 ккал/моль)

/// Проверяет последовательность петли из четырёх оснований на наличие бонуса.
static double tetraloop_gain(const helix &h)
{
    static const char *tetra[8] = {"uucg", "gaaa", "gcaa", "gaga", "guga", "ggaa", "uacg", "gcga"};
    if (h.C - h.B - 1 != 4)
        return 0.0;
    std::string s = main_sequence.substr(h.B + 1, 4);
    for (const char *t : tetra)
        if (s == t)
            return 20.0;
    return 0.0;
}

// ===================== МУЛЬТИПЕТЛЯ: мисматч-гейны ветвей и корня =====================

// C: BranchMloopMismatchGain. g1 — непарных нт перед ветвью (5' сторона),
// g2 — после (3' сторона). dangl5_used — их static-флаг: 5' висячий конец
// нельзя посчитать дважды внутри одной мультипетли.

/// Распределяет вклад соседних оснований между ветвями мультипетли.
static double branch_mm_gain(int g1, int g2, const helix &h, bool firstcall, bool &dangl5_used)
{
    if (firstcall)
        dangl5_used = false;
    if (g1 == 0)
    {
        if (g2 == 0)
        {
            dangl5_used = true;
            return 0.0;
        }
        if (g2 == 1)
        {
            dangl5_used = true;
            return out3_gain(h);
        }
        dangl5_used = false;
        return out3_gain(h);
    }
    if (g1 == 1)
    {
        if (g2 == 0)
        {
            if (dangl5_used)
                return 0.0;
            dangl5_used = true;
            return out5_gain(h);
        }
        if (g2 == 1)
        {
            if (dangl5_used)
                return out3_gain(h);
            dangl5_used = true;
            return out_mm_gain(h);
        }
        if (dangl5_used)
        {
            dangl5_used = false;
            return out3_gain(h);
        }
        dangl5_used = false;
        return out_mm_gain(h);
    }
    // g1 >= 2
    if (g2 == 0)
    {
        dangl5_used = true;
        return out5_gain(h);
    }
    if (g2 == 1)
    {
        dangl5_used = true;
        return out_mm_gain(h);
    }
    dangl5_used = false;
    return out_mm_gain(h);
}

// C: RootMloopMismatchGain. g_first — участок между верхом корневой спирали
// и первой ветвью (их L2), g_last — между последней ветвью и низом корневой
// (их L1).

/// Учитывает крайние промежутки у замыкающей спирали.
static double root_mm_gain(int g_first, int g_last, const helix &h)
{
    if (g_last <= 1)
    {
        if (g_first <= 1)
            return 0.0;
        return in3_gain(h);
    }
    if (g_first <= 1)
        return in5_gain(h);
    return in_mm_gain(h);
}

// C: Jaeger1989MultiLoopEner (без их множителя 500, см. constants.h)

/// Вычисляет вклад размера и числа ветвей мультипетли.
static double multiloop_gain(int unpaired, int n_helices)
{
    return multiloop_penalty_multiplier * (-46 - 4 * unpaired - n_helices);
}

// ===================== ПЕТЛИ =====================

// ---------- Старая модель петель (исходная, energy_model = 0) ----------
// Воспроизводит исходный код: одна шпилечная таблица на все типы петель,
// мисматчи через helix::mismatchpartin/out (с их прежними индексами),
// мультипетля = внутренняя петля от суммарной длины.

/// Задаёт энергию шпильки по исходной формуле.
static void old_hairpin_energy(loop *lp, int loop_lenght)
{
    if (loop_lenght <= 3)
        lp->energy = -(lenght_energy(loop_lenght)) * 100;
    else
        lp->energy = -(lenght_energy(loop_lenght) + lp->heliset1->get(lp->input_helix)->mismatchpartin()) * 100;
}

/// Суммирует вклады длины и соседей внутренней петли в модели old.
static void old_internal_energy(loop *lp, int loop_length)
{
    int out_index = lp->output_helix[0];
    int now_energy = 0;
    now_energy += lenght_energy(loop_length);
    now_energy += lp->heliset1->get(lp->input_helix)->mismatchpartin();
    now_energy += lp->heliset1->get(out_index)->mismatchpartout();
    lp->energy = -now_energy * 100;
}

/// Выбирает правила расчёта шпильки по модели энергии.
void loop::hairpin_energy(int loop_lenght)
{
    if (energy_model == 0)
    {
        old_hairpin_energy(this, loop_lenght);
        return;
    }
    // C (GraEner, лист графа): exp_S_H[l] + (l > 3 ? in_mm : 0) + тетралуп-бонус
    std::shared_ptr<helix> in = heliset1->get(input_helix);
    if (energy_model == TURNER_2004)
    {
        energy = Turner2004::calories * Turner2004::hairpin(main_sequence, in->B, in->C);
        return;
    }
    double gain = lenght_energy(loop_lenght);
    if (loop_lenght > 3)
        gain += in_mm_gain(*in);
    gain += tetraloop_gain(*in);
    energy = -gain * 100.0;
}

/// Различает стекинг, выпячивание и петлю с двумя неспаренными сторонами.
void loop::internal_energy(int l_loop, int r_loop)
{
    // Старая модель зависела только от суммарной длины петли.
    if (energy_model == 0)
    {
        old_internal_energy(this, l_loop + r_loop);
        return;
    }

    // C: bulge(siz_A, siz_B, child, parent) — и выпячивание, и внутренняя петля
    std::shared_ptr<helix> in = heliset1->get(input_helix);      // родитель (их Hel[j])
    std::shared_ptr<helix> out = heliset1->get(output_helix[0]); // ребёнок  (их Hel[i])
    if (energy_model == TURNER_2004)
    {
        energy = Turner2004::calories * Turner2004::interior(main_sequence, in->B, in->C, out->A, out->D);
        return;
    }

    int n_min = std::min(l_loop, r_loop);
    int n_max = std::max(l_loop, r_loop);
    double gain;

    if (n_min == 0)
    {
        if (n_max > 1)
        {
            // выпячивание без стекинга: exp_S_B[N_max]
            gain = bulge_lenght_energy(n_max);
        }
        else if (n_max == 1)
        {
            // 1-нт выпячивание: exp_S_B[1] + стекинг через выпячивание
            // (их HelCalc_stack(parent.B, child.A, child.D, parent.C))
            gain = -bulge_G[1] + FreeEnergy[stack_index(main_sequence[in->B], main_sequence[in->C],
                                                        main_sequence[out->A], main_sequence[out->D])];
        }
        else
        {
            // n_max == 0: непрерывный (коаксиальный) стекинг двух спиралей.
            // ОТЛИЧИЕ от их кода: они прибавляли бы ещё exp_S_B[1] = -3.9 ккал,
            // но в их перечне спиралей такая пара всегда сливается в одну
            // длинную спиралю с чистым стекингом — здесь то же самое.
            gain = FreeEnergy[stack_index(main_sequence[in->B], main_sequence[in->C], main_sequence[out->A],
                                          main_sequence[out->D])];
        }
    }
    else
    {
        // внутренняя петля: exp_S_I[N] + асимметрия + in_mm(родитель) + out_mm(ребёнок)
        gain =
            internal_lenght_energy(n_min + n_max) + asymmetry_gain(n_min, n_max) + in_mm_gain(*in) + out_mm_gain(*out);
    }
    energy = -gain * 100.0;
}

/// Выбирает тип петли по числу выходящих спиралей и рассчитывает энергию.
void loop::energy_calculation()
{
    // Входная спираль
    std::shared_ptr<helix> in_helix = heliset1->get(input_helix);
    int loop_length = 0;

    switch (output_helix.size())
    {
    // 1️⃣ Hairpin (шпилька)
    case 0: {
        loop_length = in_helix->C - in_helix->B - 1; // длина петли
        lenght_of_loop = loop_length;
        hairpin_energy(loop_length);
        break;
    }

    // 2️⃣ Внутренняя петля / выпячивание / непрерывный стекинг
    case 1: {
        int out_index = output_helix[0];
        std::shared_ptr<helix> out_helix = heliset1->get(out_index);

        int l_loop = out_helix->A - in_helix->B - 1; // левая петля
        int r_loop = in_helix->C - out_helix->D - 1; // правая петля
        if (l_loop < 0)
            l_loop = 0;
        if (r_loop < 0)
            r_loop = 0;
        loop_length = l_loop + r_loop;
        lenght_of_loop = loop_length;

        internal_energy(l_loop, r_loop);
        break;
    }

    // 3️⃣ Мультипетля (C: ветка multiloop в GraEner)
    default: {
        this->sort(); // сортируем выходные спирали по позиции

        // ── Старая модель: мультипетля не выделялась, считалась как
        // "внутренняя" петля: сумма непарных участков между ветвями
        // плюс по 1 за каждую ветвь (учёт ветви в длине петли). ──
        if (energy_model == 0)
        {
            loop_length = 0;
            int in_B = in_helix->B, in_C = in_helix->C;
            int output_count = (int)output_helix.size();
            for (int i = 0; i < output_count; ++i)
            {
                std::shared_ptr<helix> out_helix = heliset1->get(output_helix[i]);
                if (out_helix->A > in_B)
                    loop_length += (out_helix->A - in_B - 1);
                in_B = out_helix->D;
            }
            if ((in_C - in_B - 1) >= 0)
                loop_length += (in_C - in_B - 1);
            loop_length += output_count;
            lenght_of_loop = loop_length;
            old_internal_energy(this, loop_length);
            break;
        }

        int n = static_cast<int>(output_helix.size());
        std::vector<std::shared_ptr<helix>> out_h(n);
        for (int i = 0; i < n; ++i)
            out_h[i] = heliset1->get(output_helix[i]);

        // Непарные участки вдоль цепи:
        // gap[0]     — от верха входной спирали до первой ветви;
        // gap[i]     — между ветвями i-1 и i;
        // gap[n]     — от последней ветви до низа входной спирали.
        std::vector<int> gap(n + 1);
        gap[0] = out_h[0]->A - in_helix->B - 1;
        for (int i = 1; i < n; ++i)
            gap[i] = out_h[i]->A - out_h[i - 1]->D - 1;
        gap[n] = in_helix->C - out_h[n - 1]->D - 1;
        for (int &g : gap)
            if (g < 0)
                g = 0;

        loop_length = 0;
        for (int g : gap)
            loop_length += g;
        lenght_of_loop = loop_length;

        if (energy_model == TURNER_2004)
        {
            // Каждое плечо, включая замыкающее, даёт один концевой вклад.
            int value = Turner2004::multibranch(n + 1, loop_length);
            value += Turner2004::terminal(Turner2004::pair_type(main_sequence[in_helix->B], main_sequence[in_helix->C]));
            for (const auto &h : out_h)
                value += Turner2004::terminal(Turner2004::pair_type(main_sequence[h->A], main_sequence[h->D]));
            energy = Turner2004::calories * value;
            break;
        }

        // Энтропийная часть: формула Jaeger 1989 (-46 - 4*size - hels)
        double gain = multiloop_gain(loop_length, n + 1);

        // Мисматч-гейны ветвей (их BranchMloopMismatchGain).
        // Отличие от их GraEner: каждая ветвь учитывается ровно один раз
        // (у них последний вызов ошибочно повторял предпоследнюю ветвь).
        bool dangl5_used = false;
        for (int i = 0; i < n; ++i)
        {
            bool firstcall = (i == 0 || i == n - 1); // как у них: первый и последний вызовы сбрасывают флаг
            gain += branch_mm_gain(gap[i], gap[i + 1], *out_h[i], firstcall, dangl5_used);
        }

        // Мисматч-гейн корневой спирали (их RootMloopMismatchGain)
        gain += root_mm_gain(gap[0], gap[n], *in_helix);

        energy = -gain * 100.0;
        break;
    }
    }
}

/// Суммирует вклады спиралей и петель для всей структуры.
void foldings::energy_calculation()
{
    folding_energy = 0.0;
    loops_energy = 0.0;

    if (folding.empty())
        return;

    double helises_energy = 0.0;

    // === Считаем энергию петель и спиралей ===
    for (size_t i = 0; i < folding.size(); ++i)
    {
        std::shared_ptr<loop> loop2 = folding[i];
        loops_energy += loop2->energy;

        std::shared_ptr<helix> helix1 = heliset1->get(loop2->input_helix);
        helises_energy += helix1->energy;
    }

    // === Внешняя петля (C: GraEner(..., outcall=1) для корневых спиралей) ===
    // У Turner даже при dangles=0 остаётся штраф концевых AU/GU.
    if (energy_model == TURNER_2004 || use_exterior_energy)
    {
        // Корневая спираль = существующая спираль, не являющаяся ветвью
        // (output) ни одной петли.
        std::vector<char> is_output(heliset_size, 0);
        for (const auto &lp : folding)
            for (int o : lp->output_helix)
                is_output[o] = 1;

        int L = (int)main_sequence.size();
        for (int idx : index_exists_true())
        {
            if (is_output[idx])
                continue;
            std::shared_ptr<helix> h = heliset1->get(idx);
            if (energy_model == TURNER_2004)
            {
                const int type = Turner2004::pair_type(main_sequence[h->A], main_sequence[h->D]);
                loops_energy += Turner2004::calories * Turner2004::terminal(type);
                continue;
            }
            double gain;
            if (h->A > 0)
                gain = (h->D < L - 1) ? out_mm_gain(*h) : out5_gain(*h);
            else
                gain = (h->D < L - 1) ? out3_gain(*h) : 0.0;
            loops_energy -= gain * 100.0;
        }
    }

    // === Итоговая энергия структуры ===
    folding_energy = loops_energy + helises_energy;
}
