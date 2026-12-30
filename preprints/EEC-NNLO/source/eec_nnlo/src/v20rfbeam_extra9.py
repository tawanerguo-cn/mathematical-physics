"""9-only descendants of the eight additional native groups. K units."""
from v20rfbeam_extra_base import split,pattern
from v20rfbeam import save,load,path,evaluate_block,reduce,fingerprint,defaultdict,powers,time
import argparse,gc

def run(names=None):
    counts,parts=split()
    jobs=[]
    for key,L in parts.items():
        p,m=pattern(key)
        if m!=9:continue
        for c,V in L.items():
            assert all(J==(9,)for (_,J,x,d)in V)
            name=key+'_'+str(c)
            jobs.append((len(V),name,(-2,(7,15),(9,),p,c),
               [[j,x,d,w.numerator,w.denominator,0]for (j,J,x,d),w in sorted(V.items())]))
    tag='_extra9_rows'
    rec=load(tag)if path(tag).exists()else {}
    for count,name,k,V in sorted(jobs):
        if names and name not in names:continue
        sig=fingerprint(k,V)
        if name in rec:
            assert rec[name]['input_sha256']==sig
            continue
        t=time.monotonic()
        print('start',name,count,flush=True)
        stats,L=reduce(k,V,1,verbose=True)
        assert stats['kind']=='moving'
        rec[name]=dict(key=k,input_sha256=sig,**stats,rows=L)
        save(tag,rec)
        gc.collect()
        print('done',name,count,len(L),round(time.monotonic()-t,2),flush=True)
    if len(rec)==len(jobs):
        ans=evaluate_block('moving',rec)
        assert set(ans)==set(rec)
        save('_extra9',dict(b={k:dict(zip(powers,v))for k,v in ans.items()},scope='Internal partial fractions only. Included in v20rfbeam_extra.'))
        print('extra9 total',len(rec),flush=True)

if __name__=='__main__':
    a=argparse.ArgumentParser()
    a.add_argument('--names',nargs='+')
    run(a.parse_args().names)

