"""Public metadata queries only. No local material is transmitted."""
from light_tools import *
from urllib.parse import quote,urlencode
import os,time,csv
PATH=P(__file__).resolve().parent
os.chdir(PATH)
GL='("metallic glass*" | "glassy alloy*" | "bulk amorphous" | "glass formation" | "glass forming" | "supercooled liquid*" | "noncrystalline alloy*" | "amorphous alloy*")'
RODS='(diameter | "critical thickness" | "glass forming range" | "highest glass-forming" | "maximum thickness" | "glass-forming region" | "bulk sample*" | "casting rod*" | "critical size" | "critical cooling rate")'
NE='(platinum | Pt | palladium | Pd | gold | Au | Ag | silver)'
PP='("Pt Ag P" | "Pt P Ag" | "Ag Pt P" | "Ag P Pt" | "Pd Si Co" | "Co Pd Si" | "Pd Co Si" | "Co Si Pd" | "Si Co Pd" | "Si Pd Co" | "Pd Ag P" | "Pt Pd P" | "Pd Pt P" | "Pd Si X" | "Pd Si M" | "Pt P X" | "Pt X P")'
SE={
 '01':GL+' + '+PP,
 '02':GL+' + '+NE+' + '+RODS+' + ("Pt-based" | "Pd-based" | "Au-based" | "Ag-based" | "gold-based" | "silver-based" | "platinum-based" | "palladium-based")',
 '03':'("noncrystalline" | "glass-forming" | "glassy" | "metallic glasses" | "glass forming" | "amorphous alloys" | "critical diameter") + (jewelry | jeweller* | jewell* | "high fineness" | "950 platinum" | " 18 carat " | "precious metal*") + '+NE,
 '04':'("块体非晶" | "金属玻璃" | "大块非晶" | "非晶合金" | "玻璃形成能力") + ("Pt基" | "Pd基" | "Au基" | "Ag基" | 铂基 | 银基 | 金基 | 钯基 | 白金 | 贵金属 | 钯硅 | 铂磷 | 钴钯 | 银铂)',
 '05':'("metallic glass*" | "glassy alloy*" | "bulk amorphous" | "glass formation" | "glass forming") + (silicon | phosphorus | phosphorous | metalloid* | "Si-based" | "P-based") + ("casting diameter" | "critical size" | "castability" | "glass-forming range" | "critical diameter" | "maximum diameter" | "rod diameter" | "thick rod" | "casting thickness" | "commercial purity")',
 '06':GL+' + ("Pd Fe P" | "Pd Co P" | "Pd Ir P" | "Pd Ag Si" | "Pd Pt Si" | "Pt Ge Si" | "Pt Ni Si" | "Pt Co Si" | "Pt P Si" | "Pt Ag Si" | "Pt Si P" | "Pt Si C" | "Pt Cu Si" | "Pt Si B" | "Pt Si Ge" | "Pt Si Ni" | "Pt Si Ag" | "Pt Si Co" | "Pt Si Cu" | "Au Ni Si" | "Au Si Ni" | "Au Ag Ge" | "Au Pd Ge" | "Au Ge Pd" | "Au Cu Ge" | "Au Ge Cu" | "Au Si Sn")',
 '07':GL+' + (gold | palladium | platinum | silver) + ("ternary" | "fundamental studies" | ternar* | "three-element" | "three component" | pseudobinar* | "third component") + ("bulk glass" | "glass forming" | "glass formation" | "bulk metallic" | casting | high-temperature | bulk | castability | molten)',
 '08':GL+' + ("Fe P Si" | "Pd Cu Ge" | "Pd Ge Cu" | "Pd Ge Si" | "Pd Si Ge" | "Pt Ge P" | "Pt P Ge" | "Ir P Si" | "Ru P Si" | "Ni P Ge" | "Pd Fe Si" | "Fe Pd Si" | "Pd C Si" | "Pd Si C" | "Pd Al Si" | "Pd Si Al" | "Pd B Si" | "Pd Si B" | "Pt B P" | "Pt P B" | "Pd B P" | "Pd P B" | "Au Be Si" | "Au Si Be")',
 '09':'("metallic glasses" | "metallic glass" | "amorphous alloys") + ("high-throughput" | "combinatorial" | "alloy libraries" | "screening") + (Pt | Pd | Au | Ag | silver | gold | platinum | palladium) + (casting | "bulk glass formation" | "bulk metallic glass" | "rod diameter")',
 '10':GL+' + ("minor additions" | "addition of Ag" | "addition of Pt" | "addition of Pd" | "addition of Au" | "microalloying" | "addition of gold" | "addition of palladium" | "additions of Ag" | "addition of silver") + ("cast" | bulk | cylindrical | diameter | "critical size")',
 '11':'("glassy alloy*" | "metallic glass*" | "bulk amorphous" | "bulk metallic" | "amorphous alloy*") + (composition | system | region | range | ternary) + ("bulk glassy rods" | "mold-cast rod*" | "critical rod diameters" | "largest diameters" | "rod diameters" | "fully glassy rods" | "maximum casting diameter" | "critical casting diameters" | "critical diameters" | "composition-dependent diameters") + (P | Si | Pt | Pd | Au | Ag)',
 '12':'("Ti Pd S" | "Ti S Pd" | "Pd S Ti" | "S Pd Ti" | "Ni S Ti" | "Pd Zr S" | "Pd S Zr" | "Zr Pd S" | "Pd Nb S" | "Pd Al Gd" | "Pd Mg Ti" | "Pd Ti Si" | "Pd Si Ti" | "Pd Si Zr" | "Pd Zr Si" | "Ni Ta Pt" | "Pt Ni Ta" | "Ir Ni Pt" | "Pt Ni Nb" | "Ni Nb Pt") + '+GL,
 '13':'("Pd基" | "钯基" | "钯合金" | "铂基" | "金基" | "铂合金" | "白金" | "铂系" | "钯硅" | "贵金属" | "金合金") + ("非晶" | "块体非晶" | "非晶态合金" | "形成能力") + (合金 | 制备 | 材料)',
 '14':'("glass-forming alloys" | "glassy alloy" | "bulk metallic glass" | "high glass-forming ability" | "bulk amorphous alloys") + (ternary | "three component" | "quasi-binary" | "binary eutectic") + (Pt | Pd | Au | Ag) + (cast* | diameter | bulk)',
}
DC={
 'a':'titles.title:("metallic glass" OR "metallic glasses" OR "glassy alloys" OR "amorphous alloys" OR "bulk amorphous") AND (titles.title:(palladium OR platinum OR gold OR silver OR "Pd-Si" OR "Pt-P" OR "Pt-Ag" OR "Pt-Cu" OR "Au-Cu" OR "Pd-Ge" OR "Pd-P" OR "Pd-Pt" OR "Ag-Mg" OR "Ag-Pt") OR descriptions.description:(platinum OR palladium OR silver OR "glass forming" OR "critical casting diameter")) AND types.resourceTypeGeneral:(Dataset OR Dissertation OR Text OR Collection)',
 'b':'titles.title:("metallic glass" OR "amorphous alloys" OR "bulk metallic glasses" OR "glass forming ability" OR "glass-forming ability") AND (descriptions.description:("critical diameters" OR "rod diameter" OR "critical casting thickness" OR "casting diameter" OR "cast rods" OR "bulk glassy rods" OR "critical thicknesses" OR "critical casting size" OR "suction casting") OR titles.title:("alloy library" OR "alloy libraries" OR "glass-forming range" OR "casting size" OR "critical diameter" OR "glass formation window"))',
 'c':'titles.title:("Pd-Co-Si" OR "Pd-Si-Co" OR "Co-Pd-Si" OR "Pt-Ag-P" OR "Ag-Pt-P" OR "Pt-P-Ag" OR "Pt-Pd-P" OR "Pd-Ge-Cu" OR "Pd-Cu-Ge" OR "Pd-Si-X" OR "Pt-Si-B" OR "Pt-P-X" OR "Pt-rich" OR "Pd-rich" OR "platinum-based glasses" OR "palladium-based glasses") AND (descriptions.description:(metallic OR glass* OR amorphous) OR titles.title:(glass* OR amorphous))',
 'd':'(titles.title:("metallic glasses" OR "metallic glass" OR "glassy alloys" OR "amorphous alloys") OR titles.title:("glass-forming ability" OR "glass forming ability")) AND types.resourceTypeGeneral:(Dissertation OR Dataset OR Collection) AND descriptions.description:(palladium OR platinum OR "Pd" OR "Pt" OR "critical size" OR phosphorus OR phosphorous OR "silver" OR gold OR jewelry)',
 'e':'(titles.title:("metallic glass" OR "metallic glasses" OR "amorphous alloys" OR "bulk amorphous" OR "glass forming ability") OR titles.title:("glassy alloys" OR "glass-forming ability" OR "glass forming alloys")) AND (descriptions.description:("bulk samples" OR "bulk glass formation" OR "bulk forming" OR "castability" OR "melt fluxing" OR "fluxing" OR "precious metal" OR "copper mold casting" OR "bulk glass forming" OR "Pt-based" OR "Pd-based" OR "Au-based" OR "Ag-based") OR titles.title:(platinum OR palladium OR "jewelry" OR "precious"))',
}
def urls():
    where={f'd_{k}.json':'https://api.datacite.org/dois?'+urlencode({'query':v,'page[size]':'250','fields[dois]':'doi,titles,url,relatedIdentifiers,types,publicationYear,descriptions,publisher'})for k,v in DC.items()}
    where.update({f's_{k}.json':'https://api.semanticscholar.org/graph/v1/paper/search/bulk?query='+quote(v)+'&fields=title,year,externalIds,openAccessPdf,journal&year=1960-' for k,v in SE.items()})
    return where
if __name__=='__main__':
    P('queries.json').write_text(json.dumps({'DataCite':DC,'SemanticScholar':SE},indent=1,ensure_ascii=False),encoding='utf8')
    for k,url in urls().items():
        if P(k).is_file():continue
        get((k,url))
        time.sleep((6 if k.startswith('s') else 1))
