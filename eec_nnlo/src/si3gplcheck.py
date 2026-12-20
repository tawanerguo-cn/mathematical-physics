"""Check the 739-state solution against the three-sector series, no fit."""
from si3gpl import solve,ROOT,json,time,sys,mp
def check(grid):
    mp.dps=60
    target=json.loads((ROOT/'results/si3series.json').read_text())['rows']
    tail=json.loads((ROOT/'results/si3tail.json').read_text())['tail']['126']
    start=time.time()
    rows=[]
    for e in [target[i] for i in [4,3,6,0,1,2,5,7,8]]:
        z=e['z']
        ref=mp.mpf(tail if str(z)=='0.99' else e['values'][-1][-1])
        a=[]
        for n in grid:
            t=solve(z,n,78)
            v=mp.mpf(t.mid().str(53,radius=False))
            print(z,n,mp.nstr(v,26),mp.nstr(v-ref,6),time.time()-start,flush=True)
            a.append(dict(N=n,dps=78,mid=str(v),radius=str(t.rad()),absdiff=str(abs(v-ref))))
        rows.append(dict(z=z,series=str(ref),values=a))
        (ROOT/'results/si3gplcheck.json').write_text(json.dumps(rows,indent=2)+'\n')
if __name__=='__main__':check(list(map(int,sys.argv[1:])) or [82,115])
