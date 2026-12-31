from tables import *
def main():
    ref={r['archive_id']:r for r in rows(B/'table_index.csv')}
    jobs=[]
    for v in rows(B/'vistatables.csv'):
        did=v['obs_publisher_did'];k=did.split('?')[-1].replace(':','-')
        tag=ref.get(did,dict(key=k,archive_id=did,cutout='',catname='',kind='SODA'))
        if v['obs_collection']=='VVVX' and ('2024-09' in k or '2024-11' in k):continue
        jobs.append(dict(**tag,collection=v['obs_collection'],mjd=v['t_min'],em_min=v['em_min']))
    save('all_index.csv',jobs)
    with concurrent.futures.ThreadPoolExecutor(3) as pool:list(pool.map(get,jobs))
if __name__=='__main__':main()
