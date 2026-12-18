// Каталоги допустимых пар и спиралей для заданной последовательности.
#include <vector>
#include <string>
#include <memory>
#include <algorithm>
#include <map>
#include <cmath>
#include "heliset.hpp"

using namespace GlobalConstants;

/// Индексирует пары, их совместимость и связи с позициями цепи.
pairset::pairset()
{
    chained_pairs.resize(main_sequence.size());
    for (int i = 0; i < main_sequence.length(); ++i)
    {
        for (int j = i + 1; j < main_sequence.length(); ++j)
        {
            if (((main_sequence[i] == 'c' && main_sequence[j] == 'g') ||
                 (main_sequence[i] == 'g' && main_sequence[j] == 'c') ||
                 (main_sequence[i] == 'a' && main_sequence[j] == 'u') ||
                 (main_sequence[i] == 'u' && main_sequence[j] == 'a') ||
                 (main_sequence[i] == 'g' && main_sequence[j] == 'u') ||
                 (main_sequence[i] == 'u' && main_sequence[j] == 'g')) &&
                (j - i) > minloop)
            {

                pairs.push_back(std::make_shared<Kinetics::pair>(i, j));

                chained_pairs[i].push_back(pairs.size() - 1);
            }
        }
    }
    pairset_size = pairs.size();
    Compatible.resize(pairs.size(), std::vector<int8_t>(pairs.size(), 0));
    for (int i = 0; i < pairs.size(); ++i)
    {
        for (int j = i; j < pairs.size(); ++j)
        {
            if (i == j)
                Compatible[i][j] = 0;
            else if (pairs[i]->A == pairs[j]->A || pairs[i]->B == pairs[j]->B || pairs[i]->B == pairs[j]->A ||
                     pairs[i]->A == pairs[j]->B)
            {
                Compatible[i][j] = 0;
                Compatible[j][i] = 0;
            }
            else if ((pairs[i]->A < pairs[j]->A && pairs[i]->B > pairs[j]->A && pairs[i]->B < pairs[j]->B) ||
                     (pairs[i]->A > pairs[j]->A && pairs[i]->B > pairs[j]->B && pairs[i]->A < pairs[j]->B))
            {
                Compatible[i][j] = 0;
                Compatible[j][i] = 0;
            }
            else
            {
                Compatible[i][j] = 1;
                Compatible[j][i] = 1;
            }
        }
    }
    potentialy_neibors.resize(pairs.size());
    for (int i = 0; i < pairset_size; ++i)
    {
        for (int j = 0; j < pairset_size; ++j)
        {
            if ((pairs[i]->A == pairs[j]->A + 1) && (pairs[i]->B == pairs[j]->B - 1) ||
                (pairs[i]->A == pairs[j]->A - 1) && (pairs[i]->B == pairs[j]->B + 1))
                potentialy_neibors[i].push_back(j);
        }
    }
}

/// Находит пару по её индексу в каталоге.
std::shared_ptr<Kinetics::pair> pairset::get(int i)
{
    return pairs[i];
}

/// Ищет спирали по диагоналям матрицы комплементарности и фильтрует их.
heliset::heliset(const std::string s)
{

    std::string seq = s;
    int sl = s.length();
    std::vector<std::vector<int>> match(sl, std::vector<int>(sl, 0));

    // Заполняем матрицу match
    for (int i = 0; i < sl; i++)
    {
        for (int j = sl - 1; j > i; j--)
        {
            char chi = s[i], chj = s[j];
            if (((chi == 'a') && (chj == 'u')) || ((chi == 'u') && (chj == 'a')) || ((chi == 'c') && (chj == 'g')) ||
                ((chi == 'g') && (chj == 'c')))
            {
                match[i][j] = match[j][i] = 2;
            }
            if (((chi == 'u') && (chj == 'g')) || ((chi == 'g') && (chj == 'u')))
            {
                if (if_GU_val)
                    match[i][j] = match[j][i] = 2;
                else
                    match[i][j] = match[j][i] = 1;
            }
        }
    }

    // Ищем обратные диагонали в match
    int ls1 = -1, ls2 = -1, rs1 = -1, rs2 = -1;

    // Первая часть поиска спиралей
    for (int i = (2 * minhelix - 1); i < sl; i++)
    {
        int counter = 0;
        for (int j = 0; 2 * j <= i; j++)
        {
            if (((match[i - j][j] == 0) && (counter == 0)) || ((match[i - j][j] == 1) && (counter == 0)))
                continue;

            if ((match[i - j][j] == 2) && (counter == 0))
            {
                ls1 = j;
                rs2 = i - j;
                counter++;
                continue;
            }
            else if (((match[i - j][j] == 2) || (match[i - j][j] == 1)) && (counter != 0))
            {
                counter++;
                continue;
            }
            if ((match[i - j][j] == 0) && (counter != 0))
            {
                if (counter >= minhelix)
                {
                    if (match[i - j + 1][j - 1] == 2)
                    {
                        ls2 = j - 1;
                        rs1 = i - j + 1;
                        add_helix(ls1, ls2, rs1, rs2, seq);
                        ls1 = ls2 = rs1 = rs2 = -1;
                    }
                    else
                    {
                        counter--;
                        for (int t = 2; t < counter; t++)
                        {
                            if (counter >= minhelix)
                            {
                                if (match[i - j + t][j - t] == 2)
                                {
                                    ls2 = j - t;
                                    rs1 = i - j + t;
                                    add_helix(ls1, ls2, rs1, rs2, seq);
                                    ls1 = ls2 = rs1 = rs2 = -1;
                                    counter = 0;
                                }
                                if (match[i - j + t][j - t] == 1)
                                {
                                    counter--;
                                    continue;
                                }
                            }
                            else
                                break;
                        }
                    }
                }
                counter = 0;
            }
        }
    }

    // Вторая часть поиска спиралей
    for (int j = 1; j < sl; j++)
    {
        int i = sl - 1;
        int counter = 0;
        for (int k = 0; k < i - j; k++)
        {
            if (((match[i - k][j + k] == 0) && (counter == 0)) || ((match[i - k][j + k] == 1) && (counter == 0)))
                continue;

            if ((match[i - k][j + k] == 2) && (counter == 0))
            {
                ls1 = j + k;
                rs2 = i - k;
                counter++;
                continue;
            }
            else if (((match[i - k][j + k] == 2) || (match[i - k][j + k] == 1)) && (counter != 0))
            {
                counter++;
                continue;
            }
            if ((match[i - k][j + k] == 0) && (counter != 0))
            {
                if (counter >= minhelix)
                {
                    if (match[i - k + 1][j + k - 1] == 2)
                    {
                        ls2 = j + k - 1;
                        rs1 = i - k + 1;
                        add_helix(ls1, ls2, rs1, rs2, seq);
                        ls1 = ls2 = rs1 = rs2 = -1;
                    }
                    else
                    {
                        counter--;
                        for (int t = 2; t < counter; t++)
                        {
                            if (counter >= minhelix)
                            {
                                if (match[i - k + t][j + k - t] == 2)
                                {
                                    ls2 = j + k - t;
                                    rs1 = i - k + t;
                                    add_helix(ls1, ls2, rs1, rs2, seq);
                                    ls1 = ls2 = rs1 = rs2 = -1;
                                    counter = 0;
                                }
                                if (match[i - k + t][j + k - t] == 1)
                                {
                                    counter--;
                                    continue;
                                }
                            }
                            else
                                break;
                        }
                    }
                }
                counter = 0;
            }
        }
    }

    // Удаляем шпильки сами к себе
    for (size_t i = 0; i < helices.size(); i++)
    {
        auto sh = helices[i];
        if ((sh->A <= sh->C) && (sh->C <= sh->B))
        {
            helices.erase(helices.begin() + i--);
        }
    }

    // Удаляем одинаковые шпильки
    for (size_t i = 0; i < helices.size(); i++)
    {
        auto sh = helices[i];
        for (size_t j = i + 1; j < helices.size(); j++)
        {
            auto sh1 = helices[j];
            if ((sh->A == sh1->C) && (sh->B == sh1->D) && (sh->C == sh1->A) && (sh->D == sh1->B))
            {
                helices.erase(helices.begin() + j--);
            }
        }
    }

    // Обработка шпилек без петли или с маленькой петлей
    for (size_t i = 0; i < helices.size(); i++)
    {
        auto sh = helices[i];
        if (sh->C - sh->B <= minloop)
        {
            int helix_length = sh->Left.length();
            if (helix_length == minhelix)
            {
                helices.erase(helices.begin() + i--);
            }
            else
            {
                for (int j = 1; j < helix_length; j++)
                {
                    helix_length--;
                    if (helix_length >= minhelix)
                    {
                        if (match[sh->B - j][sh->C + j] == 2)
                        {
                            // Обновляем спираль
                            sh->B = sh->B - j;
                            sh->C = sh->C + j;
                            sh->Left = seq.substr(sh->A, sh->B - sh->A + 1);
                            sh->Right = reverse(seq.substr(sh->C, sh->D - sh->C + 1));
                            sh->energy = sh->energy_calculation(sh->Left, sh->Right);
                            break;
                        }
                        else
                            continue;
                    }
                    else
                    {
                        helices.erase(helices.begin() + i--);
                        break;
                    }
                }
            }
        }
    }

    // Удаляем спирали с энергией больше min_energy
    for (size_t i = 0; i < helices.size(); i++)
    {
        if (helices[i]->energy > min_energy)
        {
            helices.erase(helices.begin() + i--);
        }
    }

    sort();
    heliset_size = helices.size();

    // Инициализация матрицы совместимости
    Compatible.resize(heliset_size, std::vector<int8_t>(heliset_size, 0));
    for (int i = 0; i < heliset_size; i++)
    {
        for (int j = i + 1; j < heliset_size; j++)
        {
            Compatible[i][j] = Compatible[j][i] = isCompatible(helices[i], helices[j]);
        }
    }

    // Инициализация связанных пар
    bind_pairs.resize(heliset_size, std::vector<int>(heliset_size, -1));
    for (int i = 0; i < heliset_size; i++)
    {
        for (int j = i + 1; j < heliset_size; j++)
        {
            if (Compatible[i][j] == 0)
            {
                for (int k = 0; k < heliset_size; k++)
                {
                    if (k != i && k != j && Compatible[i][k] == -1 && Compatible[j][k] == -1)
                    {
                        // Логика определения связанных пар
                        bind_pairs[i][j] = bind_pairs[j][i] = k;
                    }
                }
            }
        }
    }
    for (int i = 0; i < helices.size(); ++i)
    {
        helices[i]->get_pairs();
    }
    heliset_size = helices.size();
}

/// Перечисляет также подспирали для моделирования отдельных пар.
heliset::heliset(const std::string s, int /* all_subhelices */)
{
    std::string seq = s;
    int sl = s.length();
    std::vector<std::vector<int>> match(sl, std::vector<int>(sl, 0));

    // 1. Заполнение матрицы match
    for (int i = 0; i < sl; i++)
    {
        for (int j = 0; j < sl; j++)
        {
            if (i >= j)
                continue; // Нас интересует только верхний треугольник
            char chi = s[i], chj = s[j];
            if (((chi == 'a') && (chj == 'u')) || ((chi == 'u') && (chj == 'a')) || ((chi == 'c') && (chj == 'g')) ||
                ((chi == 'g') && (chj == 'c')))
            {
                match[i][j] = 2;
            }
            else if (((chi == 'u') && (chj == 'g')) || ((chi == 'g') && (chj == 'u')))
            {
                match[i][j] = (GlobalConstants::if_GU_val) ? 2 : 1;
            }
        }
    }

    // 2. Честный перебор всех возможных начал спиралей
    for (int i = 0; i < sl; i++)
    {
        for (int j = i + GlobalConstants::minloop + 1; j < sl; j++)
        {

            // Проверяем, может ли здесь начаться стек (хотя бы одна пара)
            if (match[i][j] >= 1)
            {
                int L = 0;
                // Считаем МАКСИМАЛЬНУЮ длину стека от этой точки (i, j) внутрь
                while (i + L < sl && j - L >= 0 && (i + L) < (j - L) && // Не пересекаем центр
                       match[i + L][j - L] >= 1)
                {
                    L++;
                }

                // Если нашли потенциальный стек длиной >= minhelix
                if (L >= GlobalConstants::minhelix)
                {
                    // Генерируем ВСЕ под-спирали внутри этого стека
                    for (int len = GlobalConstants::minhelix; len <= L; ++len)
                    {
                        for (int shift = 0; shift <= L - len; ++shift)
                        {
                            int A = i + shift;
                            int B = A + len - 1;
                            int D = j - shift;
                            int C = D - len + 1;

                            // Физическая петля — это нуклеотиды МЕЖДУ B и C
                            if ((C - B - 1) >= GlobalConstants::minloop)
                            {
                                add_helix(A, B, C, D, seq);
                            }
                        }
                    }
                }
            }
        }
    }

    // 3. Очистка от дубликатов (обязательно, так как под-спирали могут пересекаться)
    std::sort(helices.begin(), helices.end(), [](const std::shared_ptr<helix> &a, const std::shared_ptr<helix> &b) {
        if (a->A != b->A)
            return a->A < b->A;
        if (a->B != b->B)
            return a->B < b->B;
        if (a->C != b->C)
            return a->C < b->C;
        return a->D < b->D;
    });

    helices.erase(std::unique(helices.begin(), helices.end(),
                              [](const std::shared_ptr<helix> &a, const std::shared_ptr<helix> &b) {
                                  return a->A == b->A && a->B == b->B && a->C == b->C && a->D == b->D;
                              }),
                  helices.end());

    heliset_size = helices.size();

    // 4. Инициализация матрицы совместимости
    Compatible.assign(heliset_size, std::vector<int8_t>(heliset_size, 0));
    for (int i = 0; i < heliset_size; i++)
    {
        for (int j = i + 1; j < heliset_size; j++)
        {
            Compatible[i][j] = Compatible[j][i] = isCompatible(helices[i], helices[j]);
        }
    }
}
/// Добавляет спираль с указанными границами плеч.
void heliset::add_helix(int A, int B, int C, int D, const std::string &seq)
{
    helices.push_back(std::make_shared<helix>(A, B, C, D, seq));
    heliset_size = helices.size();
}

/// Разворачивает правое плечо для сопоставления оснований.
std::string heliset::reverse(const std::string &s)
{
    return std::string(s.rbegin(), s.rend());
}

/// Определяет совместимость двух спиралей по взаимному расположению.
int heliset::isCompatible(std::shared_ptr<helix> a, std::shared_ptr<helix> b)
{
    if ((a->B <= b->A) && (b->A <= a->D) && (a->C <= b->D))
        return -1;
    if ((b->B <= a->A) && (a->A <= b->C) && (b->C <= a->D))
        return -1;
    if (((a->A <= b->A) && (b->A <= a->B)) || ((b->A <= a->A) && (a->A <= b->B)))
        return -1;
    if (((b->C <= a->D) && (a->D <= b->D)) || ((a->C <= b->D) && (b->D <= a->D)))
        return -1;
    return 0;
}

/// Упорядочивает каталог перед назначением индексов.
void heliset::sort()
{
    std::sort(helices.begin(), helices.end(),
              [](const std::shared_ptr<helix> &a, const std::shared_ptr<helix> &b) { return a->D < b->D; });
}

/// Возвращает спираль по индексу каталога.
std::shared_ptr<helix> heliset::get(int index)
{
    if (index >= 0 && index < heliset_size)
    {
        return helices[index];
    }
    return nullptr;
}

/// Возвращает количество спиралей.
size_t heliset::size() const
{
    return helices.size();
}

/// Предоставляет индексный доступ к спирали.
std::shared_ptr<helix> heliset::operator[](int index)
{
    return get(index);
}
