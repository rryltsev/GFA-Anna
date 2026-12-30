"""Obtain public title/abstract match lists for alternatives to the Ni-Nb set."""
from catalog import *
import time
QUERIES={
 7:'("rod diameter" | "glass-forming diameter" | "critical diameter" | "critical thickness" | "critical casting" | "maximum diameter" | "rod-shaped" | "critical glass forming" | "fluxing" | "copper mold casting" | "casting size") + (glassy | "metallic glass" | "glass formation" | "amorphous") + (phosphorus | phosphorous | silicon | germanium | metalloid*) + (ternary | "new glasses" | "three constituent" | "compositional range" | "new bulk")',
 8:'("bulk metallic glass" | "bulk glassy" | "castable amorphous" | "amorphous rods" | "metallic glass" | "glass formation" | amorphous) + ("Ni Ta B" | "Ni B Ta" | "Ni Nb Hf" | "Ni Hf Nb" | "Ni Ge Zr" | "Ni Zr Ge" | "Ni Pd Ge" | "Pd Ni Ge" | "Ni Ta Si" | "Ni Si Ta" | "Ni B W" | "Ni W B" | "Ni Nb Ge" | "Ni Ge Nb" | "Ni Mo Nb" | "Ni Nb Mo" | "Ni Zr P" | "Ni P Zr")',
 9:'("bulk metallic glass*" | "glassy alloys" | "bulk glassy" | "bulk amorphous") + (ternary | nickel | Ni) + ("diameters of" | "glassy rods" | "rods with" | "glass-forming ability" | "glass forming ability") + (maximum | critical | "new ternary" | composition* | rod*)',
 10:'(镍基 | 镍铌 | Ni | 钽基 | Ni基) + (块体非晶 | 金属玻璃 | 大块非晶) + (直径 | 三元 | 合金成分 | 玻璃形成能力 | 铜模)',
}
if __name__=='__main__':
    P('catalog_extra.json').write_text(json.dumps(QUERIES,ensure_ascii=False,indent=1),encoding='utf8')
    for idx,query in QUERIES.items():
        get(('smap'+str(idx)+'.json','https://api.semanticscholar.org/graph/v1/paper/search/bulk?query='+quote(query)+'&fields=title,year,externalIds,openAccessPdf&year=1970-'))
        time.sleep(7)
