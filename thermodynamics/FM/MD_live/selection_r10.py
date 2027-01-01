"""Build the r10 state list from pinned sources. No simulation or file writes."""
from collections import Counter, defaultdict

from snapshot_io import keyed, require


AUDIT = "chapter1/audit/"
ELEMENTS = ("Al", "Ni", "Zr", "Cu")
PILOT = {
    "AN-5.08": (101, 252, 447),
    "AN-5.10": (112, 248, 440),
    "AN-5.11": (140, 238, 422),
    "AN-1.10": (669, 84, 47),
}


def state(name, temperature, counts, role, codes, reason):
    require(set(counts) <= set(ELEMENTS) and sum(counts.values()) == 800
            and all(type(n) is int and n > 0 for n in counts.values()), name)
    require(len(counts) == {"pure": 1, "binary": 2, "alloy": 3}[role], name)
    return dict(id=name, T_K=temperature, **{e: counts.get(e, 0) for e in ELEMENTS},
                role=role, codes=codes, reason=reason)


def select(s):
    """One state per (temperature, atom counts), preserving all observation codes."""
    ledger = keyed(s.rows(s.old+"appA.csv"), 521)
    refs = keyed(s.rows(s.old+"references.csv"), 43)
    new = keyed(s.rows(s.old+"candidates.csv"), 65)
    nom = keyed(s.rows(AUDIT+"ChapterComparison/results/nominal297.csv"), 297, "code")
    an = keyed(s.rows(AUDIT+"Deffrennes/AlNiZr_91.csv"), 91, "code")
    ac = s.rows(AUDIT+"AlCuZr/results/equilibrium.csv")
    grids = {g: keyed([r for r in ac if r["geometry"] == g], 87, "code")
             for g in ("nominal", "cell800")}

    def pure(T, metals):
        result = []
        for e in metals:
            name = f"REF-{e}-{T}"
            ref = refs[name]
            require(ref["element"] == e and int(ref["T_K"]) == T, name)
            reason = ("Новая жидкая опора. Архивный протокол не подтверждён."
                      if T == 1565 else "Новая жидкая опора. В архиве нет записи при 1485 К.")
            result.append(state(name, T, {e: 800}, "pure", "", reason))
        return result

    def checked(k, screen):
        r, p = ledger[k], nom[k]
        elements = tuple(r["el"+i] for i in "123")
        counts = {e: int(r["n"+i]) for e, i in zip(elements, "123")}
        require(r["code"] == k and r["system"] == p["system"] == "-".join(elements)
                and p["T"] == r["T_K"] and p["screen"] == screen
                and p["subset"] == r["subset"] == "1" and r["phase_at_T"] == "L"
                and p["counts"] == " ".join(f"{e}={counts[e]}" for e in elements)
                and float(p["reference"]) == float(r["H_kJ_mol"])
                and r["requires_refs"] == "|".join(f"REF-{e}-{p['T']}" for e in elements), k)
        return counts

    # The binary control is a point on the nominal section of run 5, not a
    # measured ternary observation. Its experimental comparison is interpolated.
    binary = s.rows(AUDIT+"AlNiZr/input/NiZr1565.csv")
    require({r["xZr"] for r in binary if r["multiphase"] == "False"} >= {"0.6296", "0.6579"},
            "Ni-Zr interpolation interval")
    result = pure(1565, ("Al", "Ni", "Zr"))
    result.append(state("Ni36Zr64-1565", 1565, {"Ni": 288, "Zr": 512}, "binary", "",
                        "Опыт 5. Контроль бинарного вклада Ni–Zr при x(Ni) = 0,36."))
    chosen = {}
    repeats = set()
    for k, a in an.items():
        if a["status"] != "P":
            require(nom[k]["subset"] == ledger[k]["subset"] == "0", k)
            continue
        n = checked(k, "P")
        p = nom[k]
        require(p["T"] == a["T_K"] == "1565" and a["source_liq_range"] == "1"
                and a["flag_a"] == "0" and a["n_models_L"] == "5" and a["A_phase"] == "L"
                and float(a["cell_A_fL"]) == 1 and float(a["Hexp_kJmol"]) == float(p["reference"])
                and n == {e: int(a["N_"+e]) for e in ("Al", "Ni", "Zr")}, k)
        if k in new:
            v = new[k]
            require(a["previous"] == "A" and p["status"] == "no_cell_link"
                    and v["code"] == k and v["T_K"] == "1565"
                    and n == {v["el"+i]: int(v["N"+i+"_800"]) for i in "123"}, k)
            reason = "Группа P. Точной архивной ячейки при 1565 К нет."
        else:
            require(a["previous"] == "D" and p["status"] == "archive_check"
                    and p["archive_id"] == a["matching_row"] == ledger[k]["archive_id"] != "", k)
            repeats.add(k)
            reason = (f"Повтор архива № {p['archive_id']}. Совместимость не подтверждена, "
                      "возможно, сохранён только итог последнего кадра.")
        if a["series"] == "5":
            require(float(a["q"]) == 0.36, k)
            reason = "Опыт 5. " + reason
        chosen[k] = state(k, 1565, n, "alloy", k, reason)
    require(set(chosen) == set(new) | repeats and len(repeats) == 10
            and sum(k.startswith("AN-5.") for k in chosen) == 18, "AN selection")
    for k, expected in PILOT.items():
        require(tuple(chosen[k][e] for e in ("Al", "Ni", "Zr")) == expected, k)
        result.append(chosen.pop(k))
    result.extend(chosen[k] for k in sorted(chosen))

    result.extend(pure(1485, ("Al", "Cu", "Zr")))
    groups = defaultdict(list)
    require(grids["nominal"].keys() == grids["cell800"].keys(), "AC grids")
    for k in sorted(grids["nominal"]):
        a, b = grids["nominal"][k], grids["cell800"][k]
        require(a["predicted"] == b["predicted"] == ledger[k]["phase"], k)
        if a["predicted"] != "L_only":
            require(nom[k]["subset"] == ledger[k]["subset"] == "0", k)
            continue
        n = checked(k, "L_only")
        cell = f"AC_1485_{n['Al']}_{n['Cu']}_{n['Zr']}"
        require(ledger[k]["sample_key"] == cell and nom[k]["T"] == "1485"
                and all(v["cell"] == cell and v["T_K"] == "1485" and v["phases"] == "L"
                        and float(v["L_fraction"]) == 1 and float(v["D_solid_Jmol"]) > 0
                        and float(v["H_exp_nominal_kJmol"]) == float(nom[k]["reference"])
                        for v in (a, b))
                and all(abs(800*float(b[e]) - n[e]) < 1e-7 for e in n), k)
        groups[cell].append(k)
    require(len(groups) == 24 and {k: v for k, v in groups.items() if len(v) > 1}
            == {"AC_1485_429_351_20": ["AC-3.1.04", "AC-3.1.06"]}, "AC observations")
    for cell, codes in groups.items():
        result.append(state(cell, 1485, checked(codes[0], "L_only"), "alloy", "|".join(codes),
                            "По Zhou жидкость при 1485 К. Архив при 1450 К неприменим."))
    require(Counter(row["role"] for row in result) == {"pure": 6, "binary": 1, "alloy": 99}
            and len({row["id"] for row in result}) == 106
            and len({tuple(row[k] for k in ("T_K", *ELEMENTS)) for row in result}) == 106,
            "r10 unique states")
    return result
