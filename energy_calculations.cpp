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
        ////////////////////////
    // 3️⃣ Мультипетля (по модели Jaeger 1989)
    default:
    {
        // 1. Подсчитываем общую длину одноцепочечных регионов
        int single_strand_length = 0;
        int num_branches = output_helix.size() + 1; // +1 для входной спирали

        this->sort(); // сортируем выходные спирали

        int in_index = input_helix;
        int in_B = in_helix->B;
        int in_C = in_helix->C;
        int output_count = static_cast<int>(output_helix.size());

        // Длина между входной спиралью и первой выходной
        if (output_count > 0)
        {
            int first_out_index = output_helix[0];
            std::shared_ptr<helix> first_out_helix = heliset1->get(first_out_index);
            single_strand_length += (first_out_helix->A - in_helix->B - 1);
        }

        // Длины между выходными спиралями
        for (int i = 0; i < output_count - 1; ++i)
        {
            int out_index1 = output_helix[i];
            int out_index2 = output_helix[i + 1];
            std::shared_ptr<helix> out_helix1 = heliset1->get(out_index1);
            std::shared_ptr<helix> out_helix2 = heliset1->get(out_index2);
            single_strand_length += (out_helix2->A - out_helix1->D - 1);
        }

        // Длина между последней выходной спиралью и входной
        if (output_count > 0)
        {
            int last_out_index = output_helix[output_count - 1];
            std::shared_ptr<helix> last_out_helix = heliset1->get(last_out_index);
            single_strand_length += (in_helix->C - last_out_helix->D - 1);
        }

        // 2. Учитываем скользящие спирали (если есть)
        // Проверяем все пары спиралей на скольжение
        std::vector<int> all_helixes;
        all_helixes.push_back(input_helix);
        all_helixes.insert(all_helixes.end(), output_helix.begin(), output_helix.end());

        for (size_t i = 0; i < all_helixes.size(); ++i)
        {
            int next_idx = (i + 1) % all_helixes.size();
            int slid_index = heliset1->Compatible[all_helixes[i]][all_helixes[next_idx]];
            if (slid_index > 0)
            {
                std::shared_ptr<slid_helix> sh = heliset1->slid_heliset_array[slid_index];
                single_strand_length += sh->cross;
            }
        }

        // 3. Расчет энергии по модели Jaeger 1989
        // Используем те же параметры, что и в GA:
        // E = 500 * (-46 - 4 * single_strand_length - num_branches)
        // Энергия в 0.1 ккал/моль (как в GA)

        double multi_loop_energy = 500.0 * (-46.0 - 4.0 * single_strand_length - num_branches);

        // 4. Добавляем энергии терминальных mismatches для каждой спирали
        double mismatch_energy = 0.0;

        // Для входной спирали
        mismatch_energy += heliset1->get(input_helix)->mismatchpartin() * 100; // в 0.1 ккал/моль

        // Для каждой выходной спирали
        for (int out_idx : output_helix)
        {
            mismatch_energy += heliset1->get(out_idx)->mismatchpartout() * 100;
        }

        // 5. Итоговая энергия мультипетли
        energy = (multi_loop_energy + mismatch_energy)/100;

        // Для отладки (можно удалить):
        // std::cout << "Multiloop: ss_len=" << single_strand_length
        //           << ", branches=" << num_branches
        //           << ", E_multi=" << multi_loop_energy
        //           << ", E_mismatch=" << mismatch_energy
        //           << ", E_total=" << energy << std::endl;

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
