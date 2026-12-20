// Параметры модели и исходные значения энергетических таблиц для загрузки конфигурации.
#include <string>
#pragma once
#define Stock 1.75
#define R_gas 1.987 // Газовая постоянная, кал/(моль·К)
#define KELVIN 273.15 // Смещение шкалы Цельсия относительно Кельвина
namespace GlobalConstants
{
    inline constexpr double k0 = 1.e+7;                  // pair formation rate constant (c^-1)

    inline constexpr double R = 1.987;                   // газовая постоянная (кал/моль·K)

    // Единая температура для всех RT-произведений в программе.
    // Раньше было два независимых значения: CELSI=50 (в RTN) и T=323.15 (в RT).
    // Задаётся через config.txt (temperature = 37) или флаг -temp 37.
    // НЕ constexpr — значение меняется во время запуска до начала моделирования.
    inline double T_celsius = 50.0;             // температура, °C (по умолчанию 50)
    inline double T = T_celsius + KELVIN;       // температура в Кельвинах
    inline double RT = R * T;                   // R*T, кал/моль
    inline double RTN = R_gas * T / 1000.;      // R*T, ккал/моль (для lenght_energy)

    // 0 = старая модель (исходные if-цепочки и старые формулы петель,
    //     совместимость с результатами до перехода на AskDesign).

    // 1 = новая модель (Jaeger-Turner 1989 в редакции AskDesign).
    // 2 = Turner 2004, свободные энергии при 37 °C, без висячих концов.
    // Задаётся через config.txt (energy_model) или флаг -energy.
    // НЕ constexpr — устанавливается при старте до построения heliset.
    // Менять в середине расчёта нельзя: кэши (loops_list, energy_cache)
    // хранят энергии, посчитанные по выбранной модели.
    inline constexpr int TURNER_2004 = 2;
    inline int energy_model = 1;

    /// Общие обозначения для конфигурационного файла и командной строки.
    inline bool select_energy_model(const std::string &value)
    {
        if (value == "old" || value == "0")
            energy_model = 0;
        else if (value == "new" || value == "1")
            energy_model = 1;
        else if (value == "turner" || value == "2")
            energy_model = TURNER_2004;
        else
            return false;
        return true;
    }

    /// Сохраняет прежние подписи двух исходных моделей в консоли и файле серии.
    inline const char *energy_model_name(bool detailed = false)
    {
        if (energy_model == TURNER_2004)
            return "turner (Turner 2004, dangles=0, dG at 37 C)";
        if (energy_model == 0)
            return "old";
        return detailed ? "new (AskDesign/Jaeger-Turner)" : "new (AskDesign)";
    }

    // Пересчитывает все температурные величины. Вызывать ДО начала моделирования
    // (парсинг флагов / loadConfig в main.cpp делают это автоматически).
    inline void set_temperature(double celsius)
    {
        T_celsius = celsius;
        T = celsius + KELVIN;
        RT = R * T;
        RTN = R_gas * T / 1000.;
    }
    // helix set parameters
    inline constexpr int minhelix = 1;                // minimal helix size
    inline constexpr bool if_GU_val = false;           // allow terminal GU pairs
    inline constexpr int minloop = 3;
    inline constexpr int min_energy = 1;
    // Заполняются из config.txt до запуска OpenMP. Ниже значения по умолчанию.
    inline int Asymmetry[4] = {4, 3, 2, 1};
    inline int FreeEnergy[37] = /* Turner D.H. and Sugimoto N. (1988)	*/
        {
            /* RNA structure prediction				*/
            /* Ann.Rev.Biophys.Biophys.Chem. 17,	*/
            /* pp. 167-92; Table 1					*/
            /* SAME	order of pairs as is defined	*/
            /* in StaComp function					*/
            9 /*AA*/, 21 /*AC*/, 7 /*AU*/, 5 /*AG*/, 9 /*AU*/, 17 /*AG*/,
            /*UU*/ /*UG*/ /*UG*/ /*UU*/ /*UA*/ /*UC*/

            18 /*CA*/, 29 /*CC*/, 15 /*CU*/, 15 /*CG*/, 17 /*CU*/, 20 /*CG*/,
            /*GU*/ /*GG*/ /*GG*/ /*GU*/ /*GA*/ /*GC*/

            7 /*UA*/, 13 /*UC*/, 5 /*UU*/, 6 /*UG*/, 5 /*UU*/, 15 /*UG*/,
            /*GU*/ /*GG*/ /*GG*/ /*GU*/ /*GA*/ /*GC*/

            5 /*GA*/, 19 /*GC*/, 5 /*GU*/, 5 /*GG*/, 7 /*GU*/, 15 /*GG*/,
            /*UU*/ /*UG*/ /*UG*/ /*UU*/ /*UA*/ /*UC*/

            11 /*UA*/, 23 /*UC*/, 5 /*UU*/, 7 /*UG*/, 9 /*UU*/, 18 /*UG*/,
            /*AU*/ /*AG*/ /*AG*/ /*AU*/ /*AA*/ /*AC*/

            23 /*GA*/, 34 /*GC*/, 19 /*GU*/, 13 /*GG*/, 21 /*GU*/, 29 /*GG*/,
            /*CU*/ /*CG*/ /*CG*/ /*CU*/ /*CA*/ /*CC*/
            0                                  /* No complementarity */
    };
    inline int harpi_G[] = {
        /* Jaeger J.A., Turner D.H., Zuker M. PNAS */
        /*       (1989), v. 86, pp. 7706-7710      */
        100,
        100,
        100,
        45,
        55,
        49,
        51,
        52,
        55,
        58,
        59,
    };
    // Энтропия выпячивания (bulge), 0.1 ккал/моль.
    // Jaeger 1989; значения БЕЗ учёта стекинга через выпячивание
    // (стекинг для 1-нт выпячивания добавляется отдельно).
    // Используются индексы 0..5, дальше — log-формула (см. bulge_lenght_energy).
    inline int bulge_G[] = {
        /* Jaeger J.A., Turner D.H., Zuker M. PNAS (1989), v. 86, pp. 7706-7710 */
        100,
        39,
        31,
        35,
        42,
        48,
    };
    // Энтропия внутренней петли, 0.1 ккал/моль (индексы 0..6, дальше log-формула)
    inline int inter_G[] = {
        /* Jaeger J.A., Turner D.H., Zuker M. PNAS (1989), v. 86, pp. 7706-7710 */
        100,
        39,
        41,
        45,
        49,
        53,
        57,
    };
    // Висячие концы (dangling ends), 0.1 ккал/моль.
    // Порядок индексов: [нуклеотид пары][партнёр по паре][висячий нуклеотид]
    // (как в enrules.h / FillHel программы AskDesign)
    inline int Dangl_5_EndGain[4][4][4] = {
        // 5' висячий конец:        X
        //                       5'-X A...   (X свисает с 5' стороны пары A-U)
        //                           U
        {/*XA*/ {0, 0, 0, 0}, /*XA*/ {0, 0, 0, 0}, /*XA*/ {0, 0, 0, 0}, /*XA*/ {3, 3, 4, 2}},
        /* A*/ /* C*/ /* G*/ /* U*/
        {/*XC*/ {0, 0, 0, 0}, /*XC*/ {0, 0, 0, 0}, /*XC*/ {5, 3, 2, 1}, /*XC*/ {0, 0, 0, 0}},
        /* A*/ /* C*/ /* G*/ /* U*/
        {/*XG*/ {0, 0, 0, 0}, /*XG*/ {2, 3, 0, 0}, /*XG*/ {0, 0, 0, 0}, /*XG*/ {2, 2, 2, 2}},
        /* A*/ /* C*/ /* G*/ /* U*/
        {/*XU*/ {3, 1, 2, 2}, /*XU*/ {0, 0, 0, 0}, /*XU*/ {2, 2, 2, 2}, /*XU*/ {0, 0, 0, 0}},
        /* A*/ /* C*/ /* G*/ /* U*/
    };
    inline int Dangl_3_EndGain[4][4][4] = {
        // 3' висячий конец:         A X-5'   (X свисает с 3' стороны пары A-U)
        //                           U
        {/*AX*/ {0, 0, 0, 0}, /*AX*/ {0, 0, 0, 0}, /*AX*/ {0, 0, 0, 0}, /*AX*/ {8, 5, 8, 6}},
        /*A */ /*C */ /*G */ /*U */
        {/*CX*/ {0, 0, 0, 0}, /*CX*/ {0, 0, 0, 0}, /*CX*/ {17, 8, 17, 12}, /*CX*/ {0, 0, 0, 0}},
        /*A */ /*C */ /*G */ /*U */
        {/*GX*/ {0, 0, 0, 0}, /*GX*/ {11, 4, 13, 6}, /*GX*/ {0, 0, 0, 0}, /*GX*/ {8, 5, 8, 6}},
        /*A */ /*C */ /*G */ /*U */
        {/*UX*/ {7, 1, 7, 1}, /*UX*/ {0, 0, 0, 0}, /*UX*/ {12, 4, 12, 6}, /*UX*/ {0, 0, 0, 0}},
        /*A */ /*C */ /*G */ /*U */
    };

    // В их Jaeger1989MultiLoopEner стоит множитель 500:

    // (оригинальная формула Jaeger 1989 — без множителя, она же закомментирована
    // в их коде). 500 выглядит как отладочный хак: мультипетля из 0 нт и 3
    // спиралей получила бы штраф ~2300 ккал/моль. По умолчанию используем
    // каноническую формулу; для численного совпадения с их бинарником
    // поставьте здесь 500.
    inline constexpr int multiloop_penalty_multiplier = 1;
    // Добавлять ли энергию внешней (экстерьер-) петли для корневых спиралей
    // (out_mm/out3/out5, как в GraEner(..., outcall=1)). В котранскрипционной
    // кинетике 3'-конец растёт, поэтому по умолчанию выключено; включайте
    // для сравнения со статическими структурами полной длины.
    inline constexpr bool use_exterior_energy = false;
    inline int MismatchGain[4][4][4][4] =
        {   // order of INDEXES:
            //        1	   3
            //         \  /
            //          AX              Parameters according to Jaeger A.(1989),
            //          UY              PNAS, V.86, pp.7706-7710 (from ref.8 - Turner,1988
            //         /  \             with the correction - for terminal top|bott == G|U
            //        2    4            and terminal NONPAIRED AU,GC,GU pairs)

            {
                //    Y=A  C  G  U        Y=A  C  G  U        Y=A  C  G  U        Y=A  C  G  U
                {/*AA*/ {0, 0, 0, 0}, /*AC*/ {0, 0, 0, 0}, /*AG*/ {0, 0, 0, 0}, /*AU*/ {0, 0, 0, 0}},
                /*AA*/ /*AA*/ /*AA*/ /*AA*/

                {/*AA*/ {0, 0, 0, 0}, /*AC*/ {0, 0, 0, 0}, /*AG*/ {0, 0, 0, 0}, /*AU*/ {0, 0, 0, 0}},
                /*C */ /*C */ /*C */ /*C */

                {/*AA*/ {0, 0, 0, 0}, /*AC*/ {0, 0, 0, 0}, /*AG*/ {0, 0, 0, 0}, /*AU*/ {0, 0, 0, 0}},
                /*G */ /*G */ /*G */ /*G */

                {/*AA*/ {8, 10, 10, 10}, /*AC*/ {7, 7, 7, 7}, /*AG*/ {8, 10, 10, 10}, /*AU*/ {8, 8, 8, 8}}
                /*U */ /*U */ /*U */ /*U */
            },

            {
                //    Y=A  C  G  U        Y=A  C  G  U        Y=A  C  G  U        Y=A  C  G  U
                {/*CA*/ {0, 0, 0, 0}, /*CC*/ {0, 0, 0, 0}, /*CG*/ {0, 0, 0, 0}, /*CU*/ {0, 0, 0, 0}},
                /*A */ /*A */ /*A */ /*A */

                {/*CA*/ {0, 0, 0, 0}, /*CC*/ {0, 0, 0, 0}, /*CG*/ {0, 0, 0, 0}, /*CU*/ {0, 0, 0, 0}},
                /*C */ /*C */ /*C */ /*C */

                {/*CA*/ {19, 20, 19, 19}, /*CC*/ {10, 11, 10, 8}, /*CG*/ {19, 19, 19, 19}, /*CU*/ {14, 15, 14, 12}},
                /*G */ /*G */ /*G */ /*G */

                {/*CA*/ {0, 0, 0, 0}, /*CC*/ {0, 0, 0, 0}, /*CG*/ {0, 0, 0, 0}, /*CU*/ {0, 0, 0, 0}}
                /*U */ /*U */ /*U */ /*U */
            },

            {
                //    Y=A  C  G  U        Y=A  C  G  U        Y=A  C  G  U        Y=A  C  G  U
                {/*GA*/ {0, 0, 0, 0}, /*GC*/ {0, 0, 0, 0}, /*GG*/ {0, 0, 0, 0}, /*GU*/ {0, 0, 0, 0}},
                /*A */ /*A */ /*A */ /*A */

                {/*GA*/ {11, 13, 13, 13}, /*GC*/ {11, 6, 6, 5}, /*GG*/ {16, 15, 14, 15}, /*GU*/ {8, 8, 8, 7}},
                /*C */ /*C */ /*C */ /*C */

                {/*GA*/ {0, 0, 0, 0}, /*GC*/ {0, 0, 0, 0}, /*GG*/ {0, 0, 0, 0}, /*GU*/ {0, 0, 0, 0}},
                /*G */ /*G */ /*G */ /*G */

                {/*GA*/ {8, 10, 10, 10}, /*GC*/ {7, 7, 7, 7}, /*GG*/ {8, 10, 10, 10}, /*GU*/ {8, 8, 8, 8}}
                /*U */ /*U */ /*U */ /*U */
            },

            {
                //    Y=A  C  G  U        Y=A  C  G  U        Y=A  C  G  U        Y=A  C  G  U
                {/*UA*/ {10, 8, 11, 9}, /*UC*/ {7, 6, 3, 5}, /*UG*/ {11, 9, 12, 9}, /*UU*/ {3, 6, 3, 5}},
                /*A */ /*A */ /*A */ /*A */

                {/*UA*/ {0, 0, 0, 0}, /*UC*/ {0, 0, 0, 0}, /*UG*/ {0, 0, 0, 0}, /*UU*/ {0, 0, 0, 0}},
                /*C */ /*C */ /*C */ /*C */

                {/*UA*/ {14, 14, 15, 14}, /*UC*/ {8, 8, 6, 6}, /*UG*/ {15, 14, 14, 14}, /*UU*/ {8, 10, 8, 8}},
                /*G */ /*G */ /*G */ /*G */

                {/*UA*/ {0, 0, 0, 0}, /*UC*/ {0, 0, 0, 0}, /*UG*/ {0, 0, 0, 0}, /*UU*/ {0, 0, 0, 0}}
                /*U */ /*U */ /*U */ /*U */
            }};
}
