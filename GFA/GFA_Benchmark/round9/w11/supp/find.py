"""Targeted public metadata on cast series. Do not use labels as outcomes."""
from round9.w11.supp.access import *
from urllib.parse import urlencode
G='("metallic glass" | "glassy alloy" | "amorphous alloy" | "glass forming ability" | "bulk amorphous" | "glassy rods" | "metallic glasses" | "bulk glassy")'
Y='("bulk glassy" | "fully glassy" | "glass formability" | "bulk metallic" | "glassy alloys" | "glass forming" | "bulk amorphous")'
V='(diameter* | "critical size" | "casting thickness" | "glass forming thickness" | "glass forming region" | "critical dimension" | "size of" | "rod shaped" | "glassy rod" | "critical thickness")'
K='(ternar* | "third element" | "adding" | compositions | "minor alloying" | "minor addition" | "glass forming range" | "glass forming region" | "composition dependence" | "alloy series" | "different contents" | "partial replacement" | microalloying)'
groups=[
 G+' + '+V+' + (strontium | ytterbium | barium | samarium | thulium | hafnium | iridium | holmium | neodymium | erbium | lutetium | thallium | scandium)',
 G+' + '+V+' + ("Mg based" | "Ca based" | "calcium based" | "magnesium based" | "Zn based" | "Zn rich" | "Sr based" | "calcium rich" | "low-density" | alkaline*)',
 G+' + '+V+' + ("zinc addition" | "addition of Zn" | "adding Zn" | "Sn addition" | "Ca addition" | "Sr addition" | "addition of Ca" | "addition of Al" | "addition of Sn" | "addition of Ga" | "addition of Sr" | "addition of Ge")',
 G+' + '+V+' + ("zirconium copper" | "Zr Cu" | "Cu Zr" | "Cu Hf" | "Ti Cu" | "Cu Ti" | "CuTi" | "CuZr" | "Cu64Zr36") + '+K,
 Y+' + '+V+' + ("silicon addition" | "addition of silicon" | "boron addition" | "addition of boron" | "B addition" | "Si addition" | "addition of B" | "addition of Si" | "carbon addition" | "C addition" | "addition of C")',
 Y+' + '+V+' + ("in the range" | "increase from" | "increased from" | "decrease from" | "decreased from" | "varied from" | "ranging from" | "values of" | "ranged from" | "rod diameters") + '+K,
 Y+' + '+V+' + ("Mg Zn" | "Ca Mg" | "Sr Mg" | "Mg Sr" | "Nd Fe Zn" | "Zn Nd Fe" | "Ca Zn" | "Al Ni Er" | "Er Ni Al" | "Al Co Hf" | "Mg Ni Ca" | "Ca Zn Sn" | "Mg Cu")',
 Y+' + '+V+' + ("only three" | "three elements" | "three constituents" | "simple ternary" | "simple compositions" | "three component" | "three-component" | "simple alloy" | "simple system" | "pseudo binary" | "ternary eutectic" | "binary eutectic")',
 G+' + ("Nd Fe Zn" | "Nd Fe Si" | "Fe Si Nd" | "Mg Si Ni" | "Zr Cu Mo" | "Zr Cu Ta" | "Zr Cu Zn" | "Cu Zr Zn" | "Cu Zr Ta" | "Cu Zr Mo" | "Ca Mg Ni" | "Ca Zn Sn" | "Ca Sn Zn" | "Zn Mg Sr" | "Mg Zn Sr" | "Ni Nb Sb" | "Ni8Nb5" | "Ca Ni Mg" | "Zn Sr Mg" | "Mg Ni Ca")',
 '(块体非晶 | 非晶合金 | 金属玻璃 | 大块非晶) + (临界尺寸 | 临界直径 | 最大直径 | 直径 | 铜模吸铸 | 铜模铸造) + (三元 | 镁基 | 铁基 | 钕基 | 铜基 | 锆铜 | 稀土基 | 低密度)',
 Y+' + '+K+' + (diameter* | "critical size" | "thickness of" | "casting diameters") + ("new bulk" | "new series" | "new family" | "ternary alloys" | "found to form" | "glassy alloy formation" | "developed in" | "ternary systems")',
 Y+' + (diameter* | "critical thickness*" | "critical glass forming") + (high-throughput | combinatorial | mapping | compositional | accelerated | optimisation | optimization | "different compositions") + (experiments | experimental | "have been" | synthesized | cast* | "was obtained")',
 G+' + '+V+' + ("Ca Sr" | "Sr Ca" | "Mg Li" | "Mg Sn" | "Zn Sn" | "Ca Sn" | "Ba Ca" | "Ca Al" | "Sr Zn" | "Sr Cu" | "Mg Yb" | "Ca Si" | "Mg Ag" | "Zn Li" | "Mg La" | "Zn Cu" | "Mg Ni")',
]
def loop(items):
    for i in items:
        q=groups[i]
        u='https://api.semanticscholar.org/graph/v1/paper/search/bulk?'+urlencode(dict(query=q,fields='title,abstract,year,openAccessPdf,externalIds',year='1970-'))
        if (D/f'se{i}.json').exists():continue
        result=get(f'se{i}.json',u)
        if result:
            a=json.loads(result.read_bytes());print('data',i,a.get('total'),len(a.get('data',[])),flush=True)
        time.sleep(4 if result else 10)
if __name__=='__main__':loop([int(s)for s in sys.argv[1:]]or range(len(groups)))
