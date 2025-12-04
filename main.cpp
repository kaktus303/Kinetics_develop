#include <vector>
#include <string>
#include <memory>
#include <algorithm>
#include <map>
#include <cmath>
#include <iomanip>
#include "helix.hpp"
#include "heliset.hpp"
#include "folding.hpp"
#include "globals.hpp"
#include "structure.hpp"
#include <fstream>
using namespace GlobalConstants;
std::string reverseString(std::string text)
{
    std::string result_string;
    for (int i = text.length() - 1; i >= 0; --i)
    {
        result_string += text[i];
    }
    return result_string;
}
// Выводит Матрицу
void printMatrix(const std::vector<std::vector<int>> &matrix)
{
    for (const auto &row : matrix)
    {
        for (const auto &elem : row)
        {
            std::cout << elem << ' ';
        }
        std::cout << '\n';
    }
}
// Выводит петлю на экран в .() анотации
void print_Helix(helix helix, std::string sequence)
{
    for (int i = 0; i < sequence.length(); ++i)
    {
        if (helix.A <= i && helix.B >= i)
        {
            std::cout << "(";
        }
        else if (helix.C <= i && helix.D >= i)
        {
            std::cout << ")";
        }
        else
        {
            std::cout << ".";
        }
    }
    std::cout << "\n"
              << helix.energy;
}
void print_folding(foldings f, std::string seq)
{
    std::cout << f.bracket_dots(seq.length()) << "\n"
              << f.folding_energy << "\n";
}
void print_perehod(perehod &p, std::string seq)
{
    std::cout << p.structure->bracket_dots(seq.length())
              << "\n"
              << std::fixed << std::setprecision(2) << p.constant << "\n";
}
void print_vector(std::vector<bool> v)
{
    for(int i = 0; i < v.size(); ++i)
    {
        std::cout << v[i] << "\n";
    }
}

// vector<Helix> makeHeliset(string sequence)
// {
//      int sl = sequence.length();
//         std::vector<std::vector<int>> match(sl, std::vector<int>(sl));; // array of matches for letters
//         for (int i = 0; i < sl; i++)
//         {
//             for (int j = sl - 1; j > i; j--)
//             {
//                 char chi = sequence[i], chj = sequence[j];
//                 // proveruaem yavlyaetsya li para (chi,chj) kanonicheskoi ili net
//                 if (((chi == 'a') && (chj == 'u')) || ((chi == 'u') && (chj == 'a')) ||
//                         ((chi == 'c') && (chj == 'g')) || ((chi == 'g') && (chj == 'c')))
//                 {
//                     match[i][j] = match[j][i] = 2;
//                 }
//                 if ( ( (chi == 'u') && (chj == 'g')) || ( (chi == 'g') && (chj == 'u')))
//                 {
//                     if (if_GU) match[i][j] = match[j][i] = 2; // razreshaem koncevye GU
//                     else match[i][j] = match[j][i] = 1;// zapreschaem
//                     // System.out.print(match[i][j]);
//                 }
//             }
//             //System.out.print("\n");
//         }
//          int ls1 = -1, ls2 = -1, rs1 = -1, rs2 = -1;
//         for (int i = (2 * minhelix - 1); i < sl; i++)// i - stolbec, j - stroka
//         {
//             int counter = 0; // schitaet 1 i 2
//             for (int j = 0; 2 * j <= i; j++) // idem po obratnoi diagonali do osnovnoi
//             {
//                 if (((match[i - j][j] == 0) && (counter == 0)) ||           // net nachala dlya spirali
//                         ((match[i - j][j] == 1) && (counter == 0)))  continue;  // ili nachinaetsya s GU
//                 if ((match[i - j][j] == 2) && (counter == 0))
//                 {
//                     ls1 = j; // nachalo levogo plecha
//                     rs2 = i - j; // konec pravogo plecha
//                     counter++;
//                     continue;
//                 }
//                 else
//                 if (((match[i - j][j] == 2)||(match[i - j][j] == 1)) && (counter != 0))
//                 {
//                     counter++;
//                     continue;
//                 }
//                 if ( (match[i - j][j] == 0) && (counter != 0)) // t.e. match[i][j]==0
//                 {
//                     if (counter >= minhelix) // spiral nabralas' bolshe chem minhelix
//                     {
//                         if (match[i - j + 1][j - 1] == 2) // i zakanchivaetsya na GC ili AU
//                         {
//                             ls2 = j - 1; // konec levogo plecha
//                             rs1 = i - j + 1; // nachalo pravogo plecha
//                             this.add(new helix(ls1, ls2, rs1, rs2, seq));
//                             ls1 = ls2 = rs1 = rs2 = -1;
//                         }
//                         else
//                         { // esli spiral zakanchivaetsya na GU
//                             counter--;
//                             for (int t = 2; t < counter; t++)
//                             {
//                                 if (counter >= minhelix)
//                                 {
//                                     if (match[i - j + t][j - t] == 2)
//                                     {
//                                         ls2 = j - t; // konec levogo plecha
//                                         rs1 = i - j + t; // nachalo pravogo plecha
//                                         this.add(new helix(ls1, ls2, rs1, rs2, seq));
//                                         ls1 = ls2 = rs1 = rs2 = -1;
//                                         counter = 0;
//                                     }
//                                     if (match[i - j + t][j - t] == 1)
//                                     {
//                                         counter--;
//                                         continue;
//                                     }
//                                 }
//                                 else  break;
//                             }
//                         }
//                     }
//                     counter = 0;
//                 }
//             }
//         }
// }
void print_in_file(std::string s)
{
    std::ofstream out("output.txt");

    // Проверяем, удалось ли открыть файл
    if (!out.is_open())
    {
        std::cerr << "Ошибка: не удалось открыть файл для записи!" << std::endl;
    }
    else
    {
        for(int i = 0; i < foldings_list.size(); ++i)
        {
            foldings_list[i]->normalize_graph();
            out << "FOLDING № " << i << "\n";
            out << foldings_list[i]->bracket_dots(s.length()) << "\n";
            out << "Folding Energy = " << foldings_list[i]->folding_energy << "\n";
            out << "Loops Energy = " << foldings_list[i]->loops_energy << "\n";
            out << "Time Graph : ";
            for (int j = 0; j < foldings_list[i]->time_graph.size(); ++j)
            {
                out << foldings_list[i]->time_graph[j] << " ";
            }
            out << "\n";

        }
        out << std::endl;
        out.close();
    }
}
int main()
{
    // std::map<std::vector<int>, std::shared_ptr<loop>> loops_list;
    main_sequence = "ggcuuguagcucaggugguuagagcgcaccccugauaagggugaggucg";
    std::string sequence = main_sequence;
    auto heliset1 = std::make_shared<heliset>(sequence); // создаём heliset в динамической памяти
    std::vector<bool> exists(heliset1->helices.size(), false);
    exists[1] = true;
    foldings f = foldings(exists, heliset1);
    f.loops_add();
    // printf("Hello World!");

    // print_Helix(h, "AAAAAA");
    std::cout << "\n";
    // print_folding(f, sequence);
    // std::cout << "\n****" << f.loops_energy<<"*****";
    // printMatrix(heliset1->Compatible);
    std::cout << "\n";
    f.generate_perehods();
    print_folding(f, sequence);
    std::cout << "\n****" << f.loops_energy << "*****";
    std::cout << f.perehody.size() << "\n";
    for (int i = 0; i < f.perehody.size(); ++i)
    {
        if (!f.perehody[i])
        {
            std::cout << "perehody[" << i << "] is nullptr\n";
            continue;
        }
        print_perehod(*f.perehody[i], sequence);
    }
    structure s = structure(heliset1, sequence.length(), "test");
    for(int i = 0; i < M; ++i)
        s.run();
    std::cout << "||||" << foldings_list.size() << "\n" << "||||" ;
    print_in_file(sequence);

    std::cout << "\n";
    std::cout << "\n";
    std::cout << heliset1->get(foldings_list[1]->folding[0]->input_helix)->C << "\n";
    // print_vector(exists);
    return 0;
}