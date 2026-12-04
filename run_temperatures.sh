#!/usr/bin/env bash
# ============================================================================
# Серия запусков rna_simulator при разных температурах.
#
# Использование:
#   ./run_temperatures.sh                        # все температуры, параметры из config.txt
#   ./run_temperatures.sh -m 200 -see            # + любые флаги программы, общие для всех запусков
#   ./run_temperatures.sh -energy old            # серия на старой энергетической модели
#   OMP_NUM_THREADS=8 ./run_temperatures.sh      # серия в 8 потоков OpenMP
#
# Для каждой температуры T создаётся папка T<T> (например, T37), в которую
# складываются все txt-файлы результатов этого запуска + копия config.txt.
#
# ВНИМАНИЕ: приоритет параметров: defaults -> флаги -> config.txt.
# Если в config.txt есть строка "temperature = ...", она перекроет флаг -temp
# (как и для остальных параметров). Для серии по температурам уберите ключ
# temperature из config.txt. То же с ключом energy_model: он перекроет
# флаг -energy.
# ============================================================================
set -euo pipefail

TARGET="./rna_simulator"
TEMPS=(25 30 37 45 50 55 60)

# Все txt-файлы, которые программа может создать в рабочей директории
OUTPUTS=(
    output.txt logging.txt trajectory.txt run_info.txt rib_passed.txt
    heliset.txt heliset_result.txt pairset.txt
    ribo_hist_interval_0.txt ribo_hist_interval_1.txt ribo_hist_interval_2.txt
    poly_hist_interval_0.txt poly_hist_interval_1.txt poly_hist_interval_2.txt
)

if [[ ! -x "$TARGET" ]]; then
    echo "Ошибка: $TARGET не найден или не исполняемый. Сначала: make rebuild" >&2
    exit 1
fi

START_TOTAL=$SECONDS

for T in "${TEMPS[@]}"; do
    DIR="T${T}"
    mkdir -p "$DIR"

    echo "=================================================="
    echo "  Запуск при T = ${T} °C   ($(date '+%H:%M:%S'))"
    echo "=================================================="

    START_RUN=$SECONDS

    # Все переданные скрипту аргументы ("$@") пробрасываются в программу
    "$TARGET" -temp "$T" "$@"

    # Переносим результаты в папку температуры
    MOVED=0
    for f in "${OUTPUTS[@]}"; do
        if [[ -f "$f" ]]; then
            mv -f "$f" "$DIR/"
            MOVED=$((MOVED + 1))
        fi
    done

    # Копия конфига для воспроизводимости
    [[ -f config.txt ]] && cp -f config.txt "$DIR/"

    echo "  Готово: ${MOVED} файлов -> ${DIR}/   (время: $((SECONDS - START_RUN)) c)"
    echo
done

echo "Все запуски завершены за $((SECONDS - START_TOTAL)) c."
echo "Папки: ${TEMPS[*]/#/T}"
