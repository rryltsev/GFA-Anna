"""Public bibliographic metadata only. Avoid repeated URL queries."""
from light_tools import *
from urllib.parse import quote,urlencode
import csv
DC={
'dmetal1':'titles.title:("bulk metallic glasses" OR "bulk metallic glass" OR "metallic glass") AND (descriptions.description:("critical diameter" OR "critical casting" OR "rod diameter" OR "critical cooling rate") OR subjects.subject:("glass forming ability"))',
'dmetal2':'titles.title:("Ni-Nb" OR "Ni-Ta" OR "Nickel-based" OR "Nickel-niobium" OR "Ni-P" OR "Ni-Si" OR "Ni-Zr") AND (descriptions.description:(amorphous OR "metallic glass") OR titles.title:("metallic glass" OR "glassy alloy" OR "bulk amorphous"))',
'dmetal3':'titles.title:("glass-forming ability" OR "glass forming ability") AND (descriptions.description:(alloys OR metallic) OR titles.title:(alloys OR metallic))',
'dmetal4':'titles.title:("metallic glasses" OR "metallic glass" OR "bulk amorphous") AND (types.resourceTypeGeneral:Dissertation OR types.resourceTypeGeneral:Dataset) AND descriptions.description:(nickel OR Ni OR "critical thickness" OR "casting diameter" OR "critical diameter" OR "rod-shaped")',
'dmetal5':'titles.title:("metallic glasses" OR "metallic glass" OR "bulk amorphous" OR "amorphous alloys") AND (titles.title:("supplementary" OR "supporting information" OR "additional data" OR "supplemental") OR types.resourceTypeGeneral:Dataset) AND (descriptions.description:(ternary OR phosphorus OR silicon OR niobium OR tantalum) OR subjects.subject:(GFA OR phosphorus OR nickel))',
'dmetal6':'titles.title:("Impact of sulfur addition" OR "Ni-Ta-P" OR "Ni-Nb-Sb" OR "Ni-Nb-Ag" OR "minor-Sb alloyed" OR "Ni8Nb5") OR relatedIdentifiers.relatedIdentifier:("10.1016/j.jallcom.2009.10.259" OR "10.3724/SP.J.1037.2011.00074" OR "10.1063/5.0205058" OR "10.1016/S0921-5093(00)01587-2")',
}
SE={
'smap1':'("critical diameter" | "critical casting diameter" | "critical thickness" | "critical rod" | "critical glass" | "maximum diameter" | "cast rods" | "glassy rods") + ("Ni-based" | nickel | "Ni-Ta" | "Ni-Nb") + (glassy | amorphous | metallic)',
'smap2':'("glass-forming range" | "glass forming compositions" | "casting size" | "glass forming region" | "glassy phase" | "glass formation region") + ("Ni based" | nickel | "Ta based" | "Nb based") + (rod* | "alloy cast" | diameter | "bulk metallic")',
'smap3':'("Ni Ta P" | "Ni P Ta" | "Ni Nb Sb" | "Ni Nb Ag" | "Ni Sb Nb" | "Ni Ag Nb" | "Ni Nb S" | "Ni S Nb" | "Ni Nb Ta P") + (glassy | amorphous | corrosion | phosphorus | "alloy" | vitrification)',
'smap4':'("metallic glass" | "bulk amorphous" | "bulk glassy") + ("castability map" | "formation map" | "critical rod diameter" | "casting thickness" | "compositional window" | "forming window" | "formation regions" | "compositional landscape" | "casting diameter" | "critical casting thickness")',
'smap5':'("critical casting diameter" | "glass forming ability" | "critical thickness" | "glass formation" | "bulk glass" | "amorphous rod") + ("Ni P Si" | "Ni Si P" | "Ni Mn P" | "Ni P Mn" | "Ni Ti P" | "Ni P Ti" | "Ni Hf P" | "Ni P Hf" | "Ni Ta Si" | "Ni Si Ta" | "Ni Si Cr" | "Ni Cr Si" | "Ni Ir P" | "Ni P Ir" | "Ni P V" | "Ni P W")',
'smap6':'("nickel based" | "Ni based" | "Ni base" | "nickel base") + (ternary | "three component" | "ternary alloy" | "ternary system" | "third element") + (glassy | amorphous | "glass forming" | "glass formation" | "glass transition")',
}
def urls():
    m={k+'.json':'https://api.datacite.org/dois?'+urlencode({'query':v,'page[size]':'200','fields[dois]':'doi,titles,url,relatedIdentifiers,types,publicationYear,descriptions,publisher'}) for k,v in DC.items()}
    m.update({k+'.json':'https://api.semanticscholar.org/graph/v1/paper/search/bulk?query='+quote(v)+'&fields=title,year,externalIds,openAccessPdf&year=1970-' for k,v in SE.items()})
    return m
if __name__=='__main__':
    P('catalog_queries.json').write_text(json.dumps(DC|SE,ensure_ascii=False,indent=1),encoding='utf8')
    batch(urls())
