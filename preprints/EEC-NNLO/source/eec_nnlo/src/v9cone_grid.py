from v9cone_b import *
from concurrent.futures import ThreadPoolExecutor
def grid(rebuild=True):
    if rebuild:build()
    zs=['.5','.1','.9','.25','.75','.05','.95','.01','.99']
    out={}
    with ThreadPoolExecutor(max_workers=3) as ex:
        for N in (16,22):
            for z,vals in zip(zs,ex.map(lambda s:evaluate(s,N),zs)):
                print(z,N,[g[-1]for g in vals],flush=True)
                out.setdefault(z,{})[str(N)]=vals
                (ROOT/'results/v9cone_grid.json').write_text(json.dumps(dict(note='B4 raw CDR coefficients from eps^-2 through eps^2. Rows ggFF,ggFA,4q direct Ff,4q exchange FF (multiply -1/2 for FA).',points=out),indent=1)+'\n')
if __name__=='__main__':grid('--reuse' not in sys.argv)
