import root_search
from concurrent.futures import ProcessPoolExecutor
from init import SYS,csv
if __name__=='__main__':
 jobs=[(s,tuple(e),table) for s,e in SYS.items() for table in ['Gabski','Takeuchi']]
 with ProcessPoolExecutor(max_workers=7) as pool:
  data=[]
  for key,results in zip(jobs,pool.map(root_search._one,jobs)):
   print(key,results[0]['success'],results[0]['rule_failure'],flush=True)
   data.extend(results)
 csv('roots.csv',data)

