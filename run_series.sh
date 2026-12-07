#!/usr/bin/env bash
# Серия запусков rna_simulator с разным числом потоков OpenMP.
#
# Использование:
#   bash run_series.sh                      # потоки 1 2 4 8 16, флаги: -energy old -pairs
#   bash run_series.sh -t "1 4 8"           # свой список потоков
#   bash run_series.sh -- -energy new -pairs   # свои флаги программы
#
# Для каждого прогона печатает: Trajectory times, Total CPU work, wall time.
# Полные логи сохраняются в run_T<число_потоков>.log

set -u

THREADS="1 2 4 8 16"
PROG_ARGS=(-energy old -pairs)

# Разбор аргументов: -t "список потоков", всё после "--" — флаги программе
while [ $# -gt 0 ]; do
    case "$1" in
        -t)
            THREADS="$2"
            shift 2
            ;;
        --)
            shift
            PROG_ARGS=("$@")
            break
            ;;
        *)
            echo "Неизвестный аргумент: $1"
            echo "Использование: bash run_series.sh [-t \"1 2 4 8 16\"] -- [флаги rna_simulator]"
            exit 1
            ;;
    esac
done

# Проверки перед стартом
if [ ! -x ./rna_simulator ]; then
    echo "ОШИБКА: ./rna_simulator не найден или не исполняемый."
    echo "Запускай скрипт из папки проекта (где rna_simulator и config.txt)."
    exit 1
fi

if [ ! -f config.txt ]; then
    echo "ОШИБКА: config.txt не найден в текущей папке."
    exit 1
fi

echo "Потоки: $THREADS"
echo "Флаги программы: ${PROG_ARGS[*]}"
echo "Заметь время старта: однопоточный прогон может идти долго."
echo

for T in $THREADS; do
    echo "=== threads = $T ==="
    START=$(date +%s)
    OMP_NUM_THREADS=$T ./rna_simulator "${PROG_ARGS[@]}" 2>&1 \
        | tee "run_T${T}.log" \
        | grep -E "Trajectory times|Total CPU"
    END=$(date +%s)
    echo "threads = $T   wall = $((END - START)) s"
    echo
done

echo "=== СВОДКА ==="
for T in $THREADS; do
    echo "--- threads = $T ---"
    grep -E "Trajectory times|Total CPU" "run_T${T}.log" 2>/dev/null || echo "(лог не найден)"
done