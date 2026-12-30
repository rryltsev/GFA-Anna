from round9.catalog.fetch import *
from urllib.parse import quote
dois=['10.1016/j.vacuum.2025.114373','10.1016/S0921-5093(97)80050-0','10.1016/S1005-8850(07)60105-4','10.1142/S0217984904007220','10.1016/j.jnoncrysol.2022.121992','10.1016/j.jallcom.2018.05.123','10.1515/znb-2018-0153','10.1515/znb-2018-0196','10.1016/j.jallcom.2017.04.321']
if __name__=='__main__':
    parallel([(f'doi{56+i}.json','https://api.crossref.org/works/'+quote(doi,safe='/')) for i,doi in enumerate(dois)])
