"""Read-only comparison of three thesis tables with GFA_Codex/data (stdlib)."""
import argparse
import csv
from decimal import Decimal as D
from hashlib import sha256
from pathlib import Path
import re
import xml.etree.ElementTree as ET
from zipfile import ZipFile


def check(actual, expected, label):
    if actual != expected:
        raise ValueError(f"{label}: {actual!r} != {expected!r}")


def content(node):
    return "".join(x.text or "" for x in node.iterfind(".//{*}t")).strip()


def get_table(body, number):
    matches = [i for i, node in enumerate(body) if node.tag.endswith("}tbl")
               and re.match(r"Таблица\s+" + re.escape(number) + r"\b", content(body[i-1]))]
    check(len(matches), 1, number)
    index = matches[0]
    rows = [[content(c).replace("\xa0", "") for c in row.findall("{*}tc")]
            for row in body[index].findall("{*}tr")]
    return index, rows


def records(directory, name, fields=("id",)):
    with (directory / (name + ".csv")).open(encoding="utf-8-sig", newline="") as f:
        data = list(csv.DictReader(f))
    index = {tuple(r[k] for k in fields) if len(fields)>1 else r[fields[0]]: r for r in data}
    check(len(index), len(data), name)
    return index


def xyz(formula, m, factor=1):
    parts = re.findall(r"([A-Z][a-z]?)(\d+(?:\.\d+)?)", formula)
    check("".join(a+b for a,b in parts), formula, "formula")
    check(sorted(a for a,b in parts), sorted(("Zr", m, "Al")), formula)
    values = tuple(D(dict(parts)[k]) * factor for k in ("Zr", m, "Al"))
    check(sum(values), 100, formula)
    return values


def csv_xyz(row):
    return tuple(D(row[k]) for k in ("Zr", "M_at", "Al"))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("docx", type=Path)
    parser.add_argument("data", type=Path, nargs="?", default=Path("data"))
    args = parser.parse_args()
    digest = sha256(args.docx.read_bytes()).hexdigest()
    print("DOCX SHA-256", digest)
    check(digest, "cf2d1f68eb4485a4a1db59ee485d04d13f6286cb38f1d9993ffd32fd04fdac6d", "source")
    with ZipFile(args.docx) as z:
        body = list(ET.fromstring(z.read("word/document.xml")).find("{*}body"))
    _, ni = get_table(body, "2.3.1")
    _, co = get_table(body, "2.3.2")
    pos, pred = get_table(body, "2.3.3")
    check((len(ni),len(co),len(pred)), (37,44,26), "row counts including headers")
    x = records(args.data, "compositions")
    y = records(args.data, "observations")
    t = records(args.data, "tabulated_indices")
    p = records(args.data, "published", ("M","method","family"))
    check((len(x),len(y),len(t),len(p)), (45,45,44,36), "CSV rows")
    check(set(x), set(y), "ids")
    check(set(t), set(x) - {"Cu01"}, "index ids")
    censored = 0
    for m, rows, h, ph, ref in [("Ni",ni[1:],2,6,"2.3.1"), ("Co",co[2:10],4,7,"2.3.2")]:
        for n,row in enumerate(rows, start=1):
            key = f"{m}{n:02d}"
            formula = "".join(row[0].split())
            if key == "Ni31":
                check(formula, "Al15Ni27Z58", key)
                formula = formula.replace("Z58","Zr58")
            check((x[key]["M"],csv_xyz(x[key])), (m,xyz(formula,m)), key)
            if m=="Ni":
                mm = row[1].replace("˂", "<").replace(" ", "")
                relation = "lt" if mm.startswith("<") else "eq"
                censored += int(relation=="lt")
                mm = mm.removeprefix("<")
            else:
                relation = "eq"
                mm, = re.findall(r"(\d+)\[306\]", row[1])
                if key == "Co06":
                    check(re.findall(r"(\d+)\[303\]",row[1]), ["18"], key+" Wada")
            check((y[key]["relation"],D(y[key]["mm"])),(relation,D(mm)),key+" D")
            check((t[key]["table"],D(t[key]["Hmix"]),D(t[key]["PHSS"])),
                  (ref,D(row[h]),D(row[ph])),key+" indices")
        print(ref, len(rows), "matches (XYZ, relation, D, Hmix, PHSS)")
    check(censored, 10, "Ni upper limits")
    main_co = {row[0]:row for row in co[2:10]}
    second = {row[0]:row for row in co[10:] if "[306]" in row[1]}
    check(len(second),3,"Co repeats")
    for name, row in sorted(second.items()):
        first = main_co[name]
        check(sorted(re.findall(r"(\d+)\[(\d+)\]", row[1])), 
              sorted(re.findall(r"(\d+)\[(\d+)\]", first[1])), name+" D")
        check(row[4],first[4],name+" Hmix")
        print(name, "PHS/PHSS", first[6:8], "repeated as", row[6:8])
    alt = sorted(main_co, key=lambda k: D(second.get(k,main_co[k])[7]))
    check(alt, sorted(main_co,key=lambda k: D(main_co[k][7])), "Co ranking with repeats")
    families = pred[1][1:]
    for i in range(2,len(pred),4):
        if pred[i][0]:
            m, = re.findall(r"Ni|Co|Cu", pred[i][0])
        method = {"Galego’s":"Gallego", "Toop’s":"Toop"}[pred[i][1]]
        phss = [D(v) for v in pred[i+1][3:]]
        check(len(set(phss)),6, "PHSS distinct")
        order = sorted(range(6),key=phss.__getitem__)
        for rank, j in enumerate(order,1):
            key = (m,method,families[j])
            row = p[key]
            check((csv_xyz(row),D(row["PHSS"]),int(row["rank"])),
                  (xyz(pred[i][3+j],m,100),phss[j],rank), key)
        print("2.3.3",m,method,"6 matches",*(families[j] for j in order))
    paragraph = "".join(content(s) for s in body[pos+1:pos+5]).replace(" ","")
    match = re.search(r"(Zr0\.50Cu0\.42Al0\.08)\((\d+)mm\)\[351\]",paragraph)
    check((x["Cu01"]["M"],csv_xyz(x["Cu01"]),y["Cu01"]["relation"],D(y["Cu01"]["mm"])),
          ("Cu",xyz(match[1],"Cu",100),"eq",D(match[2])), "Cu01")
    print("Cu01 [351] matches the paragraph after Table 2.3.3.")
    print("All comparisons passed.")


if __name__ == "__main__":
    main()
