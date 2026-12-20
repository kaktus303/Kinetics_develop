"""Извлекает ΔG37 для режима без висячих концов из rna_turner2004.par.

Запускать вручную при обновлении данных, сборка работает с готовым tables.hpp.
Файл ViennaRNA содержит также неопределённые пары и основания (NN, N, E).
В проекте модель работает с шестью типами пар и четырьмя основаниями.
"""

import itertools
from pathlib import Path
import re
import sys


def canonical(section, pairs, bases):
    """Исключает фиктивные индексы, сохраняя порядок строк ViennaRNA."""
    # В int22 изначально нет фиктивных строк и столбцов.
    if section == "int22":
        return list(map(int, rows[section]))
    coords = itertools.product(*([range(7)] * pairs + [range(5)] * bases))
    return [int(value) for index, value in zip(coords, rows[section], strict=True)
            if 6 not in index[:pairs] and 0 not in index[pairs:]]


def table(name, shape, values):
    """Выводит массив с размерностями из спецификации параметров."""
    size = 1
    for d in shape:
        size *= d
    if len(values) != size:
        raise ValueError(f"{name}: {len(values)} значений, ожидалось {size}")
    dims = "".join(f"[{d}]" for d in shape)
    result = [f"inline constexpr int {name}{dims} = {{"]
    for i in range(0, size, 16):
        result.append("    " + ", ".join(f"{n:4d}" for n in values[i:i + 16]) + ",")
    result.append("};\n")
    return result


if __name__ == "__main__":
    data = Path(sys.argv[1]).read_text(encoding="utf-8")
    rows = {}
    for block in re.split(r"^# ", data.split("#END")[0], flags=re.M)[1:]:
        name, entries = block.split("\n", 1)
        rows[name.strip()] = re.sub(r"/\*.*?\*/", "", entries, flags=re.S).split()

    lines = [
        "// Turner 2004, ΔG37 в единицах 10 кал/моль. Генератор — generate_tables.py.",
        "// ViennaRNA Package, Institute for Theoretical Chemistry, University of Vienna.",
        "// https://github.com/ViennaRNA/ViennaRNA/blob/v2.7.2/misc/rna_turner2004.par",
        "// Условия распространения — COPYING. Индексы пар CG GC GU UG AU UA, оснований A C G U.",
        "#pragma once", "#include <string_view>", "", "namespace Turner2004::data", "{",
    ]
    for name, pairs, bases in [
        ("stack", 2, 0), ("mismatch_hairpin", 1, 2), ("mismatch_internal", 1, 2),
        ("mismatch_internal_1n", 1, 2), ("mismatch_internal_23", 1, 2),
        ("int11", 2, 2), ("int21", 2, 3), ("int22", 2, 4),
    ]:
        lines += table(name, [6] * pairs + [4] * bases, canonical(name, pairs, bases))
    for name in ("hairpin", "bulge", "internal"):
        lines += table(name, [31], [10000000 if x == "INF" else int(x) for x in rows[name]])
    for name, section, index in [
        ("ml_unpaired", "ML_params", 0), ("ml_closing", "ML_params", 2),
        ("ml_branch", "ML_params", 4), ("asymmetry", "NINIO", 0),
        ("max_asymmetry", "NINIO", 2), ("terminal_au", "Misc", 2),
    ]:
        lines.append(f"inline constexpr int {name} = {int(rows[section][index])};")
    lines += ["", "struct SpecialHairpin", "{", "    std::string_view sequence;",
              "    int energy;", "};", "inline constexpr SpecialHairpin special[] = {"]
    for name in ("Triloops", "Tetraloops", "Hexaloops"):
        fields = iter(rows[name])
        for sequence, energy, enthalpy in zip(fields, fields, fields, strict=True):
            lines.append(f'    {{"{sequence.lower()}", {int(energy)}}},')
    lines += ["};", "} // namespace Turner2004::data", ""]
    Path(__file__).with_name("tables.hpp").write_text("\n".join(lines), encoding="utf-8")
