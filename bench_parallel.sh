#!/usr/bin/env bash
# ============================================================================
# Бенчмарк масштабируемости rna_simulator (OpenMP).
#
# Прогоняет программу при разном числе потоков OMP_NUM_THREADS, замеряет
# время, считает ускорение (speedup) и эффективность распараллеливания.
#
# Использование:
#   ./bench_parallel.sh                      # потоки: 1 2 4 ... (до nproc), 3 повтора
#   ./bench_parallel.sh -t "1 2 4 8 16"      # свой список потоков
#   ./bench_parallel.sh -r 5                 # 5 повторов на каждое число потоков
#   ./bench_parallel.sh -t "1 4" -r 2 -- -energy old   # + флаги программы
#
# Требования:
#   - собранный ./rna_simulator (make rebuild)
#   - config.txt с НЕНУЛЕВЫМИ k_gr или ribo_speed (иначе программа не
#     продвигается по модельному времени — см. примечание в отчёте)
#
# Что замеряется:
#   - wall time: полное время работы процесса (сек, точность ~мс);
#   - sim time:  время собственно моделирования из logging.txt
#     (строка "Global time", целые секунды; без построения heliset/pairset).
# Для каждой конфигурации берётся ЛУЧШИЙ (минимальный) прогон — стандартная
# практика бенчмарков: минимум меньше всего загрязнён фоновой нагрузкой.
#
# Ускорение и эффективность считаются относительно ПЕРВОГО значения из
# списка потоков (обычно 1):
#   speedup    = T_базовое / T_текущее
#   efficiency = speedup / число_потоков * 100%
#
# Результаты печатаются таблицей и пишутся в CSV bench_parallel_<дата>.csv.
# ВНИМАНИЕ: txt-файлы результатов программы удаляются после каждого прогона,
# чтобы не разрастались (кроме config.txt, разумеется).
# ============================================================================
set -euo pipefail

TARGET="./rna_simulator"
REPEATS=3
THREADS=""
EXTRA_ARGS=()

# ---- разбор аргументов ----
while [[ $# -gt 0 ]]; do
    case "$1" in
        -t) THREADS="$2"; shift 2 ;;
        -r) REPEATS="$2"; shift 2 ;;
        --) shift; EXTRA_ARGS=("$@"); break ;;
        -h|--help)
            sed -n '2,40p' "$0"; exit 0 ;;
        *) echo "Неизвестный аргумент: $1 (см. --help)" >&2; exit 1 ;;
    esac
done

# ---- проверки ----
if [[ ! -x "$TARGET" ]]; then
    echo "Ошибка: $TARGET не найден. Сначала: make rebuild" >&2
    exit 1
fi
if [[ ! -f config.txt ]]; then
    echo "Ошибка: config.txt не найден. Без него умолчания k_gr=0 и ribo_speed=0" >&2
    echo "не дают программе продвигаться по модельному времени." >&2
    exit 1
fi
if ! grep -qE '^[[:space:]]*(k_gr|ribo_speed)[[:space:]]*[=:][[:space:]]*[1-9]' config.txt; then
    echo "[ПРЕДУПРЕЖДЕНИЕ] в config.txt не найден ненулевой k_gr или ribo_speed —" >&2
    echo "программа может работать бесконечно. Прерываю." >&2
    exit 1
fi

# ---- список потоков по умолчанию: 1 2 4 ... <= nproc (плюс сам nproc) ----
if [[ -z "$THREADS" ]]; then
    NP=$(nproc)
    THREADS="1"
    T=2
    while (( T < NP )); do THREADS="$THREADS $T"; T=$((T * 2)); done
    if [[ " $THREADS " != *" $NP "* ]]; then THREADS="$THREADS $NP"; fi
fi

# txt-файлы, которые программа создаёт в рабочей директории
OUTPUTS=(
    output.txt logging.txt trajectory.txt run_info.txt rib_passed.txt
    heliset.txt heliset_result.txt pairset.txt
    ribo_hist_interval_0.txt ribo_hist_interval_1.txt ribo_hist_interval_2.txt
    poly_hist_interval_0.txt poly_hist_interval_1.txt poly_hist_interval_2.txt
)

CSV="bench_parallel_$(date +%Y%m%d_%H%M%S).csv"
echo "threads,run,wall_s,sim_s" > "$CSV"

# ---- прогоны ----
declare -A BEST_WALL BEST_SIM
for T in $THREADS; do
    BEST_WALL[$T]=""
    BEST_SIM[$T]=""
    for R in $(seq 1 "$REPEATS"); do
        rm -f "${OUTPUTS[@]}" 2>/dev/null || true

        START=$(date +%s%N)
        OMP_NUM_THREADS=$T "$TARGET" "${EXTRA_ARGS[@]}" > /dev/null 2>&1
        END=$(date +%s%N)

        WALL=$(awk -v s="$START" -v e="$END" 'BEGIN { printf "%.3f", (e - s) / 1e9 }')
        # время фазы моделирования из logging.txt (может отсутствовать)
        SIM="-"
        if [[ -f logging.txt ]]; then
            SIM=$(grep -o 'Global time  = [0-9]*' logging.txt | tail -1 | grep -o '[0-9]*' || echo "-")
            [[ -z "$SIM" ]] && SIM="-"
        fi
        echo "$T,$R,$WALL,$SIM" >> "$CSV"

        if [[ -z "${BEST_WALL[$T]}" ]] || \
           awk -v a="$WALL" -v b="${BEST_WALL[$T]}" 'BEGIN { exit !(a < b) }'; then
            BEST_WALL[$T]=$WALL
            BEST_SIM[$T]=$SIM
        fi
        echo "  threads=$T run=$R  wall=${WALL}s  sim=${SIM}s"
    done
done

# ---- итоговая таблица ----
BASE_T=$(echo "$THREADS" | awk '{print $1}')
BASE=${BEST_WALL[$BASE_T]}

echo
echo "=============================================================="
echo "  Масштабируемость (лучший из $REPEATS прогонов; база: $BASE_T поток(а), ${BASE}s)"
echo "=============================================================="
printf "%-8s %12s %10s %10s %13s\n" "Потоки" "Wall, с" "Sim, с" "Speedup" "Эффективность"
echo "--------------------------------------------------------------"
for T in $THREADS; do
    W=${BEST_WALL[$T]}
    S=${BEST_SIM[$T]}
    read SPEEDUP EFF <<< $(awk -v base="$BASE" -v w="$W" -v t="$T" \
        'BEGIN { sp = base / w; printf "%.2f %.1f", sp, sp / t * 100 }')
    printf "%-8s %12s %10s %10s %12s%%\n" "$T" "$W" "$S" "$SPEEDUP" "$EFF"
done
echo "=============================================================="
echo
echo "CSV сохранён: $CSV"
echo "Подсказка: для честного замера M в config.txt должно быть >= числа потоков"
echo "(каждый поток получает целые траектории), иначе лишние потоки простаивают."
