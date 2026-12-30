r"""W16. Независимая проверка локального снимка и гида. Только чтение.

Из GFA_Benchmark запустить ..\.venv\Scripts\python.exe -B round9/w16/papers/check.py
Интернет и сторонние библиотеки не используются.
"""
from collections import Counter
from functools import lru_cache
from itertools import combinations
from pathlib import Path
from urllib.parse import unquote
import csv
import hashlib
import html
import json
import re
import unicodedata

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
W15 = ROOT / "round9/w15"
FINISH = W15 / "finish"
ORDER = [47, 9, 108, 104, 61, 21, 105, 48, 7]
DOI = "https://doi.org/"


def read(p):
    return p.read_text(encoding="utf-8-sig")


def rows(p, sep=";"):
    with p.open("r", encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream, delimiter=sep))


def canonical(doi):
    return unquote(doi.strip()).removeprefix(DOI).casefold()


def clean(value):
    raw = html.unescape(re.sub("<[^>]*>", "", value))
    return re.sub("[^a-z0-9α-ω]", "", unicodedata.normalize("NFKD", raw).casefold())


@lru_cache(None)
def source(location):
    msg = json.loads(read(ROOT / location))["message"]
    return msg.get("items", [msg])


def bibliographic():
    register = rows(W15 / "Учёт_112.csv")
    assert [int(r["№"]) for r in register] == list(range(1, 113))
    assert len({canonical(r["DOI"]) for r in register}) == 112
    assert Counter(r["Состояние"] for r in register) == {
        "В очереди": 86, "Ранее выведено из очереди": 17, "PDF пользователя": 6,
        "Вопрос закрыт по индексированному тексту": 2, "Получен PDF": 1}
    cr, active = {}, {}
    for i, r in enumerate(register, 1):
        doi = canonical(r["DOI"])
        matches = [x for x in source(r["Источник Crossref"]) if canonical(x["DOI"]) == doi]
        assert len(matches) == 1, (i, "Crossref")
        cr[i] = matches[0]
        assert clean(" ".join(cr[i]["title"])) == clean(r["Заглавие в Crossref"]), i
        if r["Состояние"] == "В очереди":
            active[i] = r
    assert len({clean(m["title"][0]) for m in cr.values()}) == 112
    # Сходные названия в учёте. Разные химические системы.
    for a, b, sa, sb in [(33, 66, "alfend", "alfegd"), (79, 92, "conita", "conbni"),
                         (18, 41, "mocob", "mgcuca"), (109, 110, "altiho", "alzrho")]:
        assert sa in clean(cr[a]["title"][0]) and sb in clean(cr[b]["title"][0])
    q = rows(FINISH / "Очередь_09.csv")
    numbers = [int(r["№"]) for r in q]
    assert len(numbers) == len(set(numbers)) == len(active) == 86
    assert set(numbers) == set(active) and numbers[:9] == ORDER
    assert Counter(r["Приоритет"] for r in q) == {
        "Первая очередь": 7, "Вторая очередь": 27, "Справочно": 44, "Вне строгой выборки": 8}
    assert Counter(r["Ветка"] for r in q) == {"Dmax": 39, "H15": 47}
    for i, r in zip(numbers, q):
        old, meta = active[i], cr[i]
        assert canonical(r["DOI"]) == canonical(r["Ссылка"]) == canonical(old["DOI"]), i
        assert r["Ссылка"].startswith(DOI)
        assert r["Приоритет"] == old["Приоритет после"] and r["Ветка"] == old["Ветка"]
        assert r["Система"] == old["Система в запросе"] and r["Что проверить"] == old["Комментарий"]
        name = meta["title"][0]
        # Различия, уже просмотренные в снимке. Проверяются строго в своей строке.
        if i == 17:
            name = name.replace("Sin-based", "Sm-based").replace("Sm-AI-Co", "Sm-Al-Co")
        elif i == 75:
            name = name.replace("AI,", "Al,")
        elif i == 83:
            name = name.split(" / ")[0]
        elif i == 107:
            name = name.replace(r"\rm", "")
        listed = clean(r["Статья"])
        assert clean(name) in listed, i
        assert clean(meta["author"][0]["family"]) in listed, i
        years = [m["date-parts"][0][0] for k, m in meta.items()
                 if k in {"published", "issued", "published-print", "published-online"}]
        assert any(str(y) in r["Статья"] for y in years), i
        if i in ORDER or i == 112:
            assert meta["volume"] in r["Статья"]
            if i == 47:
                assert "101907" in r["Статья"] and "101907" in str(meta["link"])
            else:
                assert meta["page"].replace("-", "–") in r["Статья"], i
    for label, wanted in [("Все", q), ("Приоритет", q[:7]),
            ("Новые", sorted((r for r in q if r["Добавлена"] == "да"), key=lambda x: int(x["№"])))]:
        file = read(FINISH / (label + "_DOI_09.txt")).splitlines()
        assert file == [r["DOI"] for r in wanted]
        if label == "Новые":
            assert [int(r["№"]) for r in wanted] == list(range(56, 113))
    closed = rows(FINISH / "Получены_09.csv")
    assert {int(r["№"]) for r in closed} == {25, 26, 28}
    for r in closed:
        n = int(r["№"])
        assert n not in active and canonical(r["DOI"]) == canonical(cr[n]["DOI"])
        assert (ROOT / r["Файл"]).is_file()
    table = read(FINISH / "Очередь_09.md").split("## Все позиции по приоритету")[-1]
    lines = [s.strip("|").split(" | ") for s in table.splitlines() if re.match(r"^\| \d+ \|", s)]
    assert len(lines) == 86
    for i, r, cells in zip(numbers, q, lines):
        assert i == int(cells[0]) and cells[1:3] == [r["Система"], r["Приоритет"]], i
        assert unquote(cells[3].strip()) == f"[{r['DOI']}]({DOI}{r['DOI']})", i
    print("112 distinct Crossref DOI and titles, 86 active, 57 added, 7 priority. CSV, TXT, MD agree.")
    return q, cr


def guide(q, cr):
    md = read(HERE / "notes.md")
    links = re.findall(r"\[([^\]]+)\]\(([^)]+)\)", md)
    assert len(links) == 11
    for (_, rel), name in zip(links[:2], ["Приоритет_DOI_09.txt", "Очередь_09.csv"]):
        assert (HERE / rel).resolve() == (FINISH / name).resolve()
    assert [u for _, u in links[2:]] == [r["Ссылка"] for r in q[:9]]
    assert [s for s, _ in links[2:]] == [r["DOI"] for r in q[:9]]
    records = re.findall(r"^\| (\d+) \| ([^|]+) · \[([^\]]+)\]\(([^)]+)\) \|", md, re.M)
    assert [int(t[0]) for t in records] == ORDER
    for (n, author, label, target), r in zip(records, q):
        assert author == cr[int(n)]["author"][0]["family"], n
        assert target == DOI + label == r["Ссылка"]
    print("Guide links and authors match finish. Order", *ORDER)


def abstract(p):
    meta = json.loads(read(p))["response"]["results"]["result"][0]["metadata"]
    return " ".join(meta["oaf:entity"]["oaf:result"]["description"]["$"].split())


def evidence():
    ex = set(read(ROOT / "round8/mining/excluded.txt").splitlines())
    assert len(ex) == 762
    text47 = abstract(W15 / "bulk/open47.json")
    assert all(x in text47 for x in ["Cu0.64Zr0.36", "Cu0.618Zr0.382", "Nb, Sn, Mo, Si, V, Ag, or Ta"])
    eligible = [el for el in "Nb Sn Mo Si V Ag Ta".split()
                if "-".join(sorted(["Cu", "Zr", el])) not in ex]
    assert eligible == ["Mo", "Ta"]
    g = rows(W15 / "bulk/geometry.csv", ",")
    s = [r for r in g if r["ref"] == "117"]
    rods = [r for r in s if r["listed_rod_mm"]]
    assert len(s) == 13 and len(rods) == 3
    assert all(round(float(r["label_mm"])/0.7, 1) == float(r["listed_rod_mm"]) for r in rods)
    assert "at least 10 mm" in abstract(W15 / "rare/oaire_108.json")
    ce = rows(ROOT / "round9/w14/rare/Ce_fig3a.csv", ",")
    assert [r["Ga_at_pct"] for r in ce if r["Dmm"] == "10"] == ["6", "8", "10"]
    source48 = abstract(W15 / "rare/oaire_48.json")
    assert "maximum diameters of 2, 1 and 1 mm" in source48
    alloys = re.findall(r"Gd (\d+) Fe (\d+) Al (\d+)", source48)
    gd = rows(ROOT / "round9/w11/lanthanides/gd.csv", ",")
    assert ["Gd%sFe%sAl%s" % a for a in alloys[:3]] == [r["Состав, ат.%"] for r in gd]
    maxima = [int(r["Численный Dmax, мм"]) for r in gd]
    assert maxima == [2, 1, 1] and sum(a != b for a, b in combinations(maxima, 2)) == 2
    ni = [r for r in rows(ROOT / "round6/bounds_verified.csv", ",")
          if r["doi"] == "10.1016/j.jallcom.2009.10.259"]
    assert Counter(r["threshold"] for r in ni) == {">=3":3, "<3":4}
    assert all(r["status"] == "bounds only" for r in ni)
    assert [r["location"] for r in ni if r["threshold"] == ">=3"] == [
        "Fig1.Sb0.2", "Fig1.Sb0.5", "Fig1.Sb1"]
    phase = W15 / "phases"
    h = [r for r in rows(phase / "evidence.csv", ",") if int(r["no"]) in {104, 105, 61, 21}]
    assert len(h) == 11 and all(r["new_full_section"] == "0" for r in h)
    active = {r["№"]: r["DOI"] for r in rows(FINISH / "Очередь_09.csv")}
    for r in h:
        assert canonical(r["doi"]) == canonical(active[r["no"]])
        assert hashlib.sha256((phase / r["asset"]).read_bytes()).hexdigest() == r["sha256"]
    assert "1000°C" in abstract(ROOT / "round9/w13/maps/Has_o.json")
    assert "B3 Co W3" in read(ROOT / "round9/w13/maps/1510898.cif")
    ho = read(ROOT / "round9/phase/agh.html")
    assert "600 degrees C" in ho and "Ho6Co2Al" in ho
    assert "0-67" in abstract(ROOT / "round9/w03/phase/denOpenAIRE.json")
    print("Evidence checked. No.48 has 3 maxima and 2 unequal pairs. No.07 has 7 one-size bounds.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O")
    guide(*bibliographic())
    evidence()
