#include <string>
#include "helix.hpp" // предполагается, что здесь лежит energy_helix_coef[]
#include "folding.hpp"
#include "heliset.hpp"
using namespace GlobalConstants;

// double helix::energy_calculation(const std::string Left, const std::string Right)
// {
//     double en = 0.0;
//     std::vector<double> energy_helix_coef(50, 1);
//     for (size_t i = 0; i + 1 < Left.length(); ++i)
//     {
//         char l1 = Left[i];
//         char r1 = Right[i];
//         char l2 = Left[i + 1];
//         char r2 = Right[i + 1];

//         if (l1 == 'a' && r1 == 'u')
//         {
//             if (l2 == 'a' && r2 == 'u')
//                 en -= 0.9;
//             if (l2 == 'u' && r2 == 'a')
//                 en -= 1.1;
//             if (l2 == 'c' && r2 == 'g')
//                 en -= 2.2;
//             if (l2 == 'g' && r2 == 'c')
//                 en -= 2.1;
//             if (l2 == 'u' && r2 == 'g')
//                 en -= 1.4;
//             if (l2 == 'g' && r2 == 'u')
//                 en -= 0.6;
//             continue;
//         }

//         if (l1 == 'u' && r1 == 'a')
//         {
//             if (l2 == 'a' && r2 == 'u')
//                 en -= 1.3;
//             if (l2 == 'u' && r2 == 'a')
//                 en -= 0.9;
//             if (l2 == 'c' && r2 == 'g')
//                 en -= 2.4;
//             if (l2 == 'g' && r2 == 'c')
//                 en -= 2.1;
//             if (l2 == 'u' && r2 == 'g')
//                 en -= 1.3;
//             if (l2 == 'g' && r2 == 'u')
//                 en -= 1.0;
//             continue;
//         }

//         if (l1 == 'g' && r1 == 'c')
//         {
//             if (l2 == 'a' && r2 == 'u')
//                 en -= 2.4;
//             if (l2 == 'u' && r2 == 'a')
//                 en -= 2.2;
//             if (l2 == 'c' && r2 == 'g')
//                 en -= 3.4;
//             if (l2 == 'g' && r2 == 'c')
//                 en -= 3.3 * energy_helix_coef[15];
//             if (l2 == 'u' && r2 == 'g')
//                 en -= 2.5 * energy_helix_coef[16];
//             if (l2 == 'g' && r2 == 'u')
//                 en -= 1.5 * energy_helix_coef[17];
//             continue;
//         }

//         if (l1 == 'c' && r1 == 'g')
//         {
//             if (l2 == 'a' && r2 == 'u')
//                 en -= 2.1 * energy_helix_coef[18];
//             if (l2 == 'u' && r2 == 'a')
//                 en -= 2.1 * energy_helix_coef[19];
//             if (l2 == 'c' && r2 == 'g')
//                 en -= 3.3 * energy_helix_coef[20];
//             if (l2 == 'g' && r2 == 'c')
//                 en -= 2.4 * energy_helix_coef[21];
//             if (l2 == 'u' && r2 == 'g')
//                 en -= 2.1 * energy_helix_coef[22];
//             if (l2 == 'g' && r2 == 'u')
//                 en -= 1.4 * energy_helix_coef[23];
//             continue;
//         }

//         if (l1 == 'g' && r1 == 'u')
//         {
//             if (l2 == 'a' && r2 == 'u')
//                 en -= 1.3 * energy_helix_coef[24];
//             if (l2 == 'u' && r2 == 'a')
//                 en -= 1.4 * energy_helix_coef[25];
//             if (l2 == 'c' && r2 == 'g')
//                 en -= 2.5 * energy_helix_coef[26];
//             if (l2 == 'g' && r2 == 'c')
//                 en -= 2.1 * energy_helix_coef[27];
//             if (l2 == 'u' && r2 == 'g')
//                 en += 1.3 * energy_helix_coef[28];
//             if (l2 == 'g' && r2 == 'u')
//                 en -= 0.5 * energy_helix_coef[29];
//             continue;
//         }

//         if (l1 == 'u' && r1 == 'g')
//         {
//             if (l2 == 'a' && r2 == 'u')
//                 en -= 1.0 * energy_helix_coef[30];
//             if (l2 == 'u' && r2 == 'a')
//                 en -= 0.6 * energy_helix_coef[31];
//             if (l2 == 'c' && r2 == 'g')
//                 en -= 1.5 * energy_helix_coef[32];
//             if (l2 == 'g' && r2 == 'c')
//                 en -= 1.4 * energy_helix_coef[33];
//             if (l2 == 'u' && r2 == 'g')
//                 en -= 0.5 * energy_helix_coef[34];
//             if (l2 == 'g' && r2 == 'u')
//                 en += 0.3 * energy_helix_coef[35];
//             continue;
//         }
//     }

//     return en * 1000.0; // энергия в кал/моль
// }
int StaComp(int ni, int nf)
{
    int ch;
    char nuc, opp;
    
    // Проверка комплементарности внешних оснований
    nuc = SeqCode[ni - 1]; opp = SeqCode[nf + 1];
    if (ComCode[nuc][opp] == '0') return 36;
    
    // Расчет индекса для первой пары
    switch (nuc) {
        case Ad: ch = 0; break;
        case Ci: ch = 6; break;
        case Ur: if (opp == Gu) ch = 12; else ch = 24; break;
        case Gu: if (opp == Ur) ch = 18; else ch = 30; break;
    }
    
    // Проверка комплементарности внутренних оснований  
    nuc = SeqCode[ni]; opp = SeqCode[nf];
    if (ComCode[nuc][opp] == '0') return 36;
    
    // Расчет полного индекса
    switch (nuc) {
        case Ad: break;
        case Ci: ch += 1; break;
        case Ur: if (opp == Gu) ch += 2; else ch += 4; break;
        case Gu: if (opp == Ur) ch += 3; else ch += 5; break;
    }
    return ch;
}
double helix::energy_calculation(int nii, int nff, int lim)
{
	double def = 0, lim_nii;
	int len = 0;

	lim_nii = lim - nii;
	while (++len <= lim_nii)
		def += FreeEnergy[StaComp(nii + len, nff - len)];
	return(def);
}
void loop::hairpin_energy(int loop_length)
{
    std::vector<double> energy_loops_coef(50, 1);
    if (loop_length == 3)
        energy = 5.7 * energy_loops_coef[0];
    else if (loop_length == 4 || loop_length == 5 || loop_length == 8)
        energy = 5.6 * energy_loops_coef[1];
    else if (loop_length == 6)
        energy = 5.4 * energy_loops_coef[2];
    else if (loop_length == 7)
        energy = 5.9 * energy_loops_coef[3];
    else if (loop_length == 9)
        energy = 6.4 * energy_loops_coef[4];
    else if (loop_length == 10)
        energy = 6.5 * energy_loops_coef[5];
    else if (loop_length == 11)
        energy = 6.6 * energy_loops_coef[6];
    else if (loop_length == 12)
        energy = 6.7 * energy_loops_coef[7];
    else if (loop_length == 13)
        energy = 6.8 * energy_loops_coef[8];
    else if (loop_length == 14 || loop_length == 15)
        energy = 6.9 * energy_loops_coef[9];
    else if (loop_length == 16)
        energy = 7.0 * energy_loops_coef[10];
    else if (loop_length == 17 || loop_length == 18)
        energy = 7.1 * energy_loops_coef[11];
    else if (loop_length == 19 || loop_length == 20)
        energy = 7.2 * energy_loops_coef[12];
    else if (loop_length == 21 || loop_length == 22)
        energy = 7.3 * energy_loops_coef[13];
    else if (loop_length == 23 || loop_length == 24)
        energy = 7.4 * energy_loops_coef[14];
    else if (loop_length == 25 || loop_length == 26 || loop_length == 27)
        energy = 7.5 * energy_loops_coef[15];
    else if (loop_length == 28 || loop_length == 29)
        energy = 7.6 * energy_loops_coef[16];
    else if (loop_length >= 30)
        energy = 7.7 * energy_loops_coef[17];

    energy *= 1000.0; // энергия в кал/моль
}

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