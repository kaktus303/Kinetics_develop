#include <string>
#include "helix.hpp" // предполагается, что здесь лежит energy_helix_coef[]
#include "folding.hpp"
#include "heliset.hpp"
#include "globals.hpp"
#include <cctype>
using namespace GlobalConstants;
using namespace std;
// namespace std;

double helix::energy_calculation(const std::string Left, const std::string Right)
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
                en -= 1.1;
            if (l2 == 'c' && r2 == 'g')
                en -= 2.2;
            if (l2 == 'g' && r2 == 'c')
                en -= 2.1;
            if (l2 == 'u' && r2 == 'g')
                en -= 1.4;
            if (l2 == 'g' && r2 == 'u')
                en -= 0.6;
            continue;
        }

        if (l1 == 'u' && r1 == 'a')
        {
            if (l2 == 'a' && r2 == 'u')
                en -= 1.3;
            if (l2 == 'u' && r2 == 'a')
                en -= 0.9;
            if (l2 == 'c' && r2 == 'g')
                en -= 2.4;
            if (l2 == 'g' && r2 == 'c')
                en -= 2.1;
            if (l2 == 'u' && r2 == 'g')
                en -= 1.3;
            if (l2 == 'g' && r2 == 'u')
                en -= 1.0;
            continue;
        }

        if (l1 == 'g' && r1 == 'c')
        {
            if (l2 == 'a' && r2 == 'u')
                en -= 2.4;
            if (l2 == 'u' && r2 == 'a')
                en -= 2.2;
            if (l2 == 'c' && r2 == 'g')
                en -= 3.4;
            if (l2 == 'g' && r2 == 'c')
                en -= 3.3 * energy_helix_coef[15];
            if (l2 == 'u' && r2 == 'g')
                en -= 2.5 * energy_helix_coef[16];
            if (l2 == 'g' && r2 == 'u')
                en -= 1.5 * energy_helix_coef[17];
            continue;
        }

        if (l1 == 'c' && r1 == 'g')
        {
            if (l2 == 'a' && r2 == 'u')
                en -= 2.1 * energy_helix_coef[18];
            if (l2 == 'u' && r2 == 'a')
                en -= 2.1 * energy_helix_coef[19];
            if (l2 == 'c' && r2 == 'g')
                en -= 3.3 * energy_helix_coef[20];
            if (l2 == 'g' && r2 == 'c')
                en -= 2.4 * energy_helix_coef[21];
            if (l2 == 'u' && r2 == 'g')
                en -= 2.1 * energy_helix_coef[22];
            if (l2 == 'g' && r2 == 'u')
                en -= 1.4 * energy_helix_coef[23];
            continue;
        }

        if (l1 == 'g' && r1 == 'u')
        {
            if (l2 == 'a' && r2 == 'u')
                en -= 1.3 * energy_helix_coef[24];
            if (l2 == 'u' && r2 == 'a')
                en -= 1.4 * energy_helix_coef[25];
            if (l2 == 'c' && r2 == 'g')
                en -= 2.5 * energy_helix_coef[26];
            if (l2 == 'g' && r2 == 'c')
                en -= 2.1 * energy_helix_coef[27];
            if (l2 == 'u' && r2 == 'g')
                en += 1.3 * energy_helix_coef[28];
            if (l2 == 'g' && r2 == 'u')
                en -= 0.5 * energy_helix_coef[29];
            continue;
        }

        if (l1 == 'u' && r1 == 'g')
        {
            if (l2 == 'a' && r2 == 'u')
                en -= 1.0 * energy_helix_coef[30];
            if (l2 == 'u' && r2 == 'a')
                en -= 0.6 * energy_helix_coef[31];
            if (l2 == 'c' && r2 == 'g')
                en -= 1.5 * energy_helix_coef[32];
            if (l2 == 'g' && r2 == 'c')
                en -= 1.4 * energy_helix_coef[33];
            if (l2 == 'u' && r2 == 'g')
                en -= 0.5 * energy_helix_coef[34];
            if (l2 == 'g' && r2 == 'u')
                en += 0.3 * energy_helix_coef[35];
            continue;
        }
    }

    return en * 1000.0; // энергия в кал/моль
}

// const int Ad = 0; // A
// const int Ci = 1; // C
// const int Gu = 2; // G
// const int Ur = 3; // U (или T)
// const int Ny = 5; // N (неизвестный, обрабатывается как ошибка или 0)

// // Глобальная таблица энергий (Заглушка).
// // В оригинальной программе значения берутся из tab.h/enrules.h.
// // Здесь заполнены нулями для компиляции. Вы должны заполнить их реальными данными.
// // Размер 60 выбран исходя из логики индексации в StaComp (максимальный индекс ~36 + смещение).
// // Вспомогательная функция для перевода символа в код
// int CharToCode(char c) {
//     switch (std::toupper(c)) {
//         case 'A': return Ad;
//         case 'C': return Ci;
//         case 'G': return Gu;
//         case 'U': return Ur;
//         case 'T': return Ur; // DNA/RNA совместимость
//         default: return Ny;
//     }
// }

// // Таблица комплементарности (из rnaunit.c: ComCode)
// // Проверяет, образуют ли основания пару (Watson-Crick или Wobble)
// bool IsPair(int nuc1, int nuc2) {
//     // Матрица совместимости 0 - пара, 1 - не пара (из rnaunit.c)
//     // Индексы: A=0, C=1, G=2, U=3
//     //          A  C  G  U
//     // A (0) -> 0  0  0  1 (AU)
//     // C (1) -> 0  0  1  0 (CG)
//     // G (2) -> 0  1  0  1 (GC, GU)
//     // U (3) -> 1  0  1  0 (UA, UG)
//     static const int pairs[4][4] = {
//         {0, 0, 0, 1}, // A
//         {0, 0, 1, 0}, // C
//         {0, 1, 0, 1}, // G
//         {1, 0, 1, 0}  // U
//     };

//     if (nuc1 > 3 || nuc2 > 3) return false;
//     return pairs[nuc1][nuc2] == 1;
// }

// /**
//  * Объединенная функция расчета энергии спирали.
//  * * @param Left последовательность левого плеча (5'->3')
//  * @param Right последовательность правого плеча (3'->5')
//  * @return Суммарная свободная энергия (в единицах 10 * kcal/mol)
//  */
// double helix::energy_calculation(std::string Left, std::string Right) {
//     // 1. Проверка длин
//     if (Left.length() != Right.length()) {
//         std::cerr << "Error: Helix arms must be of equal length." << std::endl;
//         return 0; // Или код ошибки
//     }

//     int len = Left.length();
//     if (len < 2) {
//         return 0; // Одиночная пара не имеет энергии стэкинга
//     }

//     int totalEnergy = 0;

//     // 2. Итерация по парам оснований (стэкинг)
//     // Мы идем от 0 до len-2, так как энергия считается между i-й парой и (i+1)-й парой.
//     // Это соответствует логике HelCalc, который суммирует StaComp.
//     for (int i = 0; i < len - 1; ++i) {

//         // Получаем коды нуклеотидов для текущего "этажа" стэка (i)
//         // В rnaunit.c это соответствует ni-1 и nf+1 (верхняя пара)
//         int nuc_top = CharToCode(Left[i]);
//         int opp_top = CharToCode(Right[i]);

//         // Получаем коды нуклеотидов для следующего "этажа" стэка (i+1)
//         // В rnaunit.c это соответствует ni и nf (нижняя пара)
//         int nuc_bot = CharToCode(Left[i+1]);
//         int opp_bot = CharToCode(Right[i+1]);

//         // Проверка на корректность нуклеотидов
//         if (nuc_top == Ny || opp_top == Ny || nuc_bot == Ny || opp_bot == Ny) {
//             continue; // Пропускаем некорректные символы
//         }

//         // Логика расчета индекса из функции StaComp / StackEnergy (rnaunit.c)

//         // Шаг 1: Базовый индекс по верхней паре
//         // Если пара не комплементарна, возвращаем штраф (в оригинале просто выход)
//         if (!IsPair(nuc_top, opp_top)) {
//              // В оригинале HelCalc не проверяет ComCode внутри цикла явно,
//              // полагаясь на HelForm, но StaComp возвращает 36 (штраф?) если нет пары.
//              // Здесь мы можем добавить штраф или продолжить.
//              // Для точности воспроизведения StaComp:
//              // if (ComCode... == '0') return 36;
//              totalEnergy += 0; // Или penalty
//              continue;
//         }

//         int ch = 0;
//         switch (nuc_top) {
//             case Ad: ch = 0; break;
//             case Ci: ch = 6; break;
//             case Ur:
//                 if (opp_top == Gu) ch = 12;
//                 else ch = 24;
//                 break;
//             case Gu:
//                 if (opp_top == Ur) ch = 18;
//                 else ch = 30;
//                 break;
//         }

//         // Шаг 2: Смещение индекса по нижней паре
//         if (!IsPair(nuc_bot, opp_bot)) {
//              // Аналогично проверке в StaComp
//              continue;
//         }

//         switch (nuc_bot) {
//             case Ad:          break; // +0
//             case Ci: ch += 1; break;
//             case Ur:
//                 if (opp_bot == Gu) ch += 2;
//                 else ch += 4;
//                 break;
//             case Gu:
//                 if (opp_bot == Ur) ch += 3;
//                 else ch += 5;
//                 break;
//         }

//         // Шаг 3: Суммирование энергии из таблицы
//         // В rnaunit.c: def += FreeEnergy[...]
//         totalEnergy += FreeEnergy[ch];
//     }

//     return (double) totalEnergy*1000;
// }
double lenght_energy(int lenght)
{
    if (lenght < 10)
    {
        return -harpi_G[lenght];
    }
    else
        return -(int)(10. * RTN * Stock * log((double)lenght / 9.)) - 58;
}
double loop::mismatchpartin()
{
    return MismatchGain[main_sequence[this->heliset1->get(input_helix)->B]][main_sequence[this->heliset1->get(input_helix)->C]][main_sequence[this->heliset1->get(input_helix)->B + 1]][main_sequence[this->heliset1->get(input_helix)->C - 1]];
}
void loop::hairpin_energy(int loop_lenght)
{
    energy = -(lenght_energy(loop_lenght) + mismatchpartin()) * 100;
}
double loop::mismatchpartout()
{
    return MismatchGain[main_sequence[this->heliset1->get(input_helix)->A]][main_sequence[this->heliset1->get(input_helix)->D]][main_sequence[this->heliset1->get(input_helix)->A + 1]][main_sequence[this->heliset1->get(input_helix)->D - 1]];
}
void loop::internal_energy(int loop_length)
{
    int out_index = output_helix[0];
    int now_energy = 0;
    now_energy += lenght_energy(loop_length);
    now_energy += this->mismatchpartin();
    now_energy += this->heliset1->get(out_index)->mismatchpartout();

    
}
// void loop::hairpin_energy(int loop_length)
// {
//     std::vector<double> energy_loops_coef(50, 1);
//     if (loop_length == 3)
//         energy = 5.7 * energy_loops_coef[0];
//     else if (loop_length == 4 || loop_length == 5 || loop_length == 8)
//         energy = 5.6 * energy_loops_coef[1];
//     else if (loop_length == 6)
//         energy = 5.4 * energy_loops_coef[2];
//     else if (loop_length == 7)
//         energy = 5.9 * energy_loops_coef[3];
//     else if (loop_length == 9)
//         energy = 6.4 * energy_loops_coef[4];
//     else if (loop_length == 10)
//         energy = 6.5 * energy_loops_coef[5];
//     else if (loop_length == 11)
//         energy = 6.6 * energy_loops_coef[6];
//     else if (loop_length == 12)
//         energy = 6.7 * energy_loops_coef[7];
//     else if (loop_length == 13)
//         energy = 6.8 * energy_loops_coef[8];
//     else if (loop_length == 14 || loop_length == 15)
//         energy = 6.9 * energy_loops_coef[9];
//     else if (loop_length == 16)
//         energy = 7.0 * energy_loops_coef[10];
//     else if (loop_length == 17 || loop_length == 18)
//         energy = 7.1 * energy_loops_coef[11];
//     else if (loop_length == 19 || loop_length == 20)
//         energy = 7.2 * energy_loops_coef[12];
//     else if (loop_length == 21 || loop_length == 22)
//         energy = 7.3 * energy_loops_coef[13];
//     else if (loop_length == 23 || loop_length == 24)
//         energy = 7.4 * energy_loops_coef[14];
//     else if (loop_length == 25 || loop_length == 26 || loop_length == 27)
//         energy = 7.5 * energy_loops_coef[15];
//     else if (loop_length == 28 || loop_length == 29)
//         energy = 7.6 * energy_loops_coef[16];
//     else if (loop_length >= 30)
//         energy = 7.7 * energy_loops_coef[17];

//     energy *= 1000.0; // энергия в кал/моль
// }

void loop::internal_energy(int loop_length)
{
    std::vector<double> energy_loops_coef(50, 1);
    if (loop_length <= 4)
        energy = 1.7 * energy_loops_coef[18];
    else if (loop_length == 5)
        energy = 1.8 * energy_loops_coef[19];
    else if (loop_length == 6)
        energy = 2.0 * energy_loops_coef[20];
    else if (loop_length == 7)
        energy = 2.2 * energy_loops_coef[21];
    else if (loop_length == 8)
        energy = 2.3 * energy_loops_coef[22];
    else if (loop_length == 9)
        energy = 2.4 * energy_loops_coef[23];
    else if (loop_length == 10)
        energy = 2.5 * energy_loops_coef[24];
    else if (loop_length == 11)
        energy = 2.6 * energy_loops_coef[25];
    else if (loop_length == 12)
        energy = 2.7 * energy_loops_coef[26];
    else if (loop_length == 13)
        energy = 2.8 * energy_loops_coef[27];
    else if (loop_length == 14)
        energy = 2.9 * energy_loops_coef[28];
    else if (loop_length == 15 || loop_length == 16)
        energy = 3.0 * energy_loops_coef[29];
    else if (loop_length == 17 || loop_length == 18)
        energy = 3.1 * energy_loops_coef[30];
    else if (loop_length == 19)
        energy = 3.2 * energy_loops_coef[31];
    else if (loop_length == 20 || loop_length == 21)
        energy = 3.3 * energy_loops_coef[32];
    else if (loop_length == 22 || loop_length == 23 || loop_length == 24)
        energy = 3.4 * energy_loops_coef[33];
    else if (loop_length == 25 || loop_length == 26)
        energy = 3.5 * energy_loops_coef[34];
    else if (loop_length == 27 || loop_length == 28 || loop_length == 29)
        energy = 3.6 * energy_loops_coef[35];
    else if (loop_length >= 30)
        energy = 3.7 * energy_loops_coef[36];

    energy *= 1000.0; // энергия в кал/моль
}
void loop::energy_calculation()
{
    // Входная спираль
    std::shared_ptr<helix> in_helix = heliset1->get(input_helix);
    int loop_length = 0;

    switch (output_helix.size())
    {
    ////////////////////////////////
    // 1️⃣ Hairpin (шпилька)
    case 0:
    {
        loop_length = in_helix->C - in_helix->B - 1; // длина петли
        hairpin_energy(loop_length);
        break;
    }

    ////////////////////////////////
    // 2️⃣ Внутренняя петля / выпячивание
    case 1:
    {
        int out_index = output_helix[0];
        std::shared_ptr<helix> out_helix = heliset1->get(out_index);

        int l_loop = out_helix->A - in_helix->B - 1; // левая петля
        int r_loop = in_helix->C - out_helix->D - 1; // правая петля
        if (l_loop < 0)
            l_loop = 0;
        if (r_loop < 0)
            r_loop = 0;
        loop_length = l_loop + r_loop;

        // Проверяем, не образуют ли они скользящую спираль
        int slid_index = heliset1->Compatible[input_helix][out_index];
        if (slid_index > 0)
        {
            std::shared_ptr<slid_helix> sh = heliset1->slid_heliset_array[slid_index];
            loop_length += sh->cross;
        }

        internal_energy(loop_length);
        break;
    }

    ////////////////////////////////
    // 3️⃣ Мультипетля
    default:
    {
        loop_length = 0;
        this->sort(); // сортируем выходные спирали

        int in_index = input_helix;
        int in_B = in_helix->B;
        int in_C = in_helix->C;
        int output_count = static_cast<int>(output_helix.size());

        for (int i = 0; i < output_count; ++i)
        {
            int out_index = output_helix[i];
            std::shared_ptr<helix> out_helix = heliset1->get(out_index);

            int out_A = out_helix->A;
            int out_D = out_helix->D;

            if (out_A > in_B)
                loop_length += (out_A - in_B - 1);

            // Проверяем на скользящую спираль
            int slid_index = heliset1->Compatible[in_index][out_index];
            if (slid_index > 0)
            {
                std::shared_ptr<slid_helix> sh = heliset1->slid_heliset_array[slid_index];
                loop_length += sh->cross;
            }

            in_B = out_D;
            in_index = out_index;
        }

        if ((in_C - in_B - 1) >= 0)
            loop_length += (in_C - in_B - 1);

        int slid_index = heliset1->Compatible[in_index][input_helix];
        if (slid_index > 0)
        {
            std::shared_ptr<slid_helix> sh = heliset1->slid_heliset_array[slid_index];
            loop_length += sh->cross;
        }

        loop_length += output_count; // добавляем количество выходных спиралей
        internal_energy(loop_length);
        break;
    }
    }
}
void foldings::energy_calculation()
{
    folding_energy = 0.0;
    loops_energy = 0.0;

    if (folding.empty())
        return;

    double helises_energy = 0.0;

    // === 1️⃣ Считаем энергию петель ===
    for (size_t i = 0; i < folding.size(); ++i)
    {
        std::shared_ptr<loop> loop2 = folding[i];
        loops_energy += loop2->energy;

        // === 2️⃣ Считаем энергию спиралей ===
        std::shared_ptr<helix> helix1 = heliset1->get(loop2->input_helix);
        helises_energy += helix1->energy;
    }

    // === 3️⃣ Вычитаем энергию пересечений (скользящих спиралей) ===
    std::vector<int> exists_helises = index_exists_true(); // индексы существующих спиралей

    for (size_t i = 0; i < exists_helises.size(); ++i)
    {
        int I = exists_helises[i];
        for (size_t j = i; j < exists_helises.size(); ++j)
        {
            int J = exists_helises[j];

            // если спирали I и J образуют скользящую спираль
            if (heliset1->Compatible[I][J] > 0)
            {
                int slid_index = heliset1->Compatible[I][J];
                std::shared_ptr<slid_helix> sh = heliset1->slid_heliset_array[slid_index];

                // уменьшаем энергию спиралей, исключая перекрытие
                helises_energy -= sh->energy_cross;
            }
        }
    }

    // === 4️⃣ Итоговая энергия структуры ===
    folding_energy = loops_energy + helises_energy;
}
int seqcode(char c)
{
    if (c == 'a')
        return 0;
    else if (c == 'c')
        return 1;
    else if (c == 'g')
        return 2;
    else if (c == 'u')
        return 3;
    else
        return -1;
}
