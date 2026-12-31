from basics import *
from motion import Time,calc
from collections import Counter,defaultdict
def run():
    obs={r['catid']:r for r in rows(B/'obs_keys.csv')}
    info={};combined=[];matches=[]
    for kind in ['main','reject']:
        source=rows(B/(kind+'SOURCES.csv'));records=[];ind=defaultdict(list)
        for n in range(0,len(source),30):
            p=B/f'{kind}_lc_{n}.csv'
            assert sha(p)==read(p.with_suffix('.csv.log'))['sha256']
            records+=rows(p)
        for r in records:
            k=(r['catid'],r['ext'],r['x'],r['y']);r['sep']=dist(float(r['ra']),float(r['de']))
            if r['sep']<.75:ind[k].append(r)
        distinct=[]
        for k,group in ind.items():
            r=group[0]
            assert len(set((u['ra'],u['de'],u['mjdobs'],u['mag'])for u in group))==1
            t=Time(float(r['mjdobs']),format='mjd');m=calc(t)
            east=(float(r['ra'])-a)*3600*cd;north=(float(r['de'])-d)*3600
            g=dict(kind=kind,date=t.utc.isot[:10],sep=r['sep'],east=east,north=north,copies=len(group),ids='|'.join(sorted(u['sourceid'] for u in group)),original=obs[k[0]]['filename'],co_sep=np.hypot(east+m['fixed_minus_comoving_east_as'],north+m['fixed_minus_comoving_north_as']))
            ref={key:val for key,val in r.items() if key not in ('sourceid','ast_res_chisq')}
            distinct.append({**g,**ref})
            matches.extend([dict(v,kind=kind)for v in group])
        combined+=distinct
        info[kind]=dict(sources=len(source),sources_with_epochs=len({u['sourceid']for u in records}),nearest_source=min(dist(float(r['ra']),float(r['de']))for r in source),rows=len(records),nearest_epoch=min(r['sep']for r in records),raw25=sum(r['sep']<=.25 for r in records),distinct25=sum(r['sep']<=.25 for r in distinct),distinct35=sum(r['sep']<=.35 for r in distinct),unshared35=sum(r['sep']<=.35 and r['ambiguous_match']=='0' for r in distinct))
    save('epoch_candidates.csv',sorted(combined,key=lambda x:x['sep']))
    save('epoch_assignments.csv',sorted(matches,key=lambda x:x['sep']))
    reg=[r for r in rows(B/'registrations.csv') if r['product']in ('pawprint','tile')]
    nb=[r for r in rows(B/'neighbors.csv') if r['product']in ('pawprint','tile')]
    info['lists']=dict(tables=len(reg),rows=sum(int(r['rows'])for r in reg),min_refs=min(int(r['n_ref'])for r in reg),nights=len(set(r['utc'][:10]for r in reg)),start=min(r['utc']for r in reg),end=max(r['utc']for r in reg),names=len(set(r['epoch_key']for r in reg)),bands=Counter(r['band'] for r in reg),products=Counter(r['product'] for r in reg),med68=np.median([float(r['r68_as'])for r in reg]),test={k:[sum(float(r[k])<=s for r in nb)for s in [.25,.35,.50]] for k in ['raw_sep','registered_sep','comoving_sep']})
    save('close_lists.csv',[r for r in nb if min(float(r['comoving_sep']),float(r['registered_sep']))<=.50])
    for n in ['VVV_CAT_V2','VVV_bandMergedSourceCat_V3']:
        cat=rows(B/(n+'.csv'));info[n]=dict(sources=len(cat),nearest=min(dist(float(r['ra2000']),float(r['dec2000'])) for r in cat))
    print(info);dump('check.json',info)
if __name__=='__main__':run()
