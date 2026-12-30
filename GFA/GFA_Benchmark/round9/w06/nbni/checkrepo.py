from round9.w06.nbni.repo import F,resolve,json,ThreadPoolExecutor
url=json.loads((F/'repo.json').read_bytes())['data']['attributes']['url']
if __name__=='__main__':
    assert url=='https://publikationen.sulb.uni-saarland.de/handle/20.500.11880/35751'
    with ThreadPoolExecutor(3)as pool:
        jobs=[pool.submit(resolve,code,url.replace('publikationen',code))for code in ('publikationen','scidok','jahrbib')]
        for j in jobs:j.result()
