#include <string>
#include "helix.hpp" // предполагается, что здесь лежит energy_helix_coef[]
#include "folding.hpp"
#include "heliset.hpp"
#include "globals.hpp"
#include <cctype>
using namespace GlobalConstants;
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

double lenght_energy(int lenght)
{
    if (lenght < 10)
    {
        return -harpi_G[lenght];
    }
    else
        return -(int)(10. * RTN * Stock * log((double)lenght / 9.)) - 58;
}

// void loop::hairpin_energy(int loop_lenght)
// {
//     energy = -(lenght_energy(loop_lenght) + heliset1->get(input_helix)->mismatchpartin()) * 100;
// }
void loop::hairpin_energy(int loop_lenght)
{
    if (loop_lenght <= 3)
        energy = -(lenght_energy(loop_lenght)) * 100;
    else
        energy = -(lenght_energy(loop_lenght) + heliset1->get(input_helix)->mismatchpartin()) * 100;
}
void loop::internal_energy(int loop_length)
{
    int out_index = output_helix[0];
    int now_energy = 0;
    now_energy += lenght_energy(loop_length);
    now_energy += heliset1->get(input_helix)->mismatchpartin();
    now_energy += heliset1->get(out_index)->mismatchpartout();
    energy = -now_energy * 100;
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
        // std::cout << "\n444 " << loop_length << " 444\n";
        lenght_of_loop = loop_length;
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
        // if (slid_index > 0)
        // {
        //     std::shared_ptr<slid_helix> sh = heliset1->slid_heliset_array[slid_index];
        //     loop_length += sh->cross;
        // }

        internal_energy(loop_length);
        break;
    }

    ////////////////////////////////
    // 3️⃣ Мультипетля
    default:
    {
        // std::cout << "|||found multiloop|||\n";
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
            // if (slid_index > 0)
            // {
            //     std::shared_ptr<slid_helix> sh = heliset1->slid_heliset_array[slid_index];
            //     loop_length += sh->cross;
            // }

            in_B = out_D;
            in_index = out_index;
        }

        if ((in_C - in_B - 1) >= 0)
            loop_length += (in_C - in_B - 1);

        int slid_index = heliset1->Compatible[in_index][input_helix];
        // if (slid_index > 0)
        // {
        //     std::shared_ptr<slid_helix> sh = heliset1->slid_heliset_array[slid_index];
        //     loop_length += sh->cross;
        // }

        loop_length += output_count; 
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

    // === Считаем энергию петель ===
    for (size_t i = 0; i < folding.size(); ++i)
    {
        std::shared_ptr<loop> loop2 = folding[i];
        loops_energy += loop2->energy;

        // === Считаем энергию спиралей ===
        std::shared_ptr<helix> helix1 = heliset1->get(loop2->input_helix);
        helises_energy += helix1->energy;
    }

    // === Вычитаем энергию пересечений (скользящих спиралей) ===
    std::vector<int> exists_helises = index_exists_true(); // индексы существующих спиралей

    for (size_t i = 0; i < exists_helises.size(); ++i)
    {
        int I = exists_helises[i];
        for (size_t j = i; j < exists_helises.size(); ++j)
        {
            int J = exists_helises[j];

            // если спирали I и J образуют скользящую спираль
            // if (heliset1->Compatible[I][J] > 0)
            // {
            //     int slid_index = heliset1->Compatible[I][J];
            //     std::shared_ptr<slid_helix> sh = heliset1->slid_heliset_array[slid_index];

            //     // уменьшаем энергию спиралей, исключая перекрытие
            //     helises_energy -= sh->energy_cross;
            // }
        }
    }

    // === 4️⃣ Итоговая энергия структуры ===
    folding_energy = loops_energy + helises_energy;
}
