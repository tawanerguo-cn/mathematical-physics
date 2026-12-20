"""Sparse face and image tests for the near-endpoint radial scales."""
import v20rfseven_guard as guard
if __name__=='__main__':guard.install(930)
from v20ninepure_support import evaluate,np,sys,stage,get,name,time
def tests(z,n):
    # The squared recoil in PP source 2 can reach 1-z when r,w=O(1-z).
    # In PG chart 10 the soft resolved v-row crosses at w of order z.
    if z<=.1:settings={10:[(1,1,c,1)for c in (1,.1,.03,.3)]}
    else:settings={2:[(c,1,c,1)for c in (1,.2,.06,.02)],
                   9:[(1,1,1,c)for c in (1,.2,.05)],
                   10:[(c,1,1,1)for c in (1,.2,.05)]}
    def run():
        rows=[]
        for i,scales in settings.items():
            for warp in scales:
                start=time.perf_counter()
                F=evaluate(z,i,n,n+1,n+3,'face',2,0,warp)
                print(z,i,n,warp,np.sum(F,0),round(time.perf_counter()-start,2),flush=True)
                rows.append(dict(chart=i,warp=warp,faces=F))
        return dict(n=n,rows=rows)
    return stage(z,f'probe_{n}',run)
if __name__=='__main__':
    for a in sys.argv[1:]:
        z,n=a.split(',')
        tests(float(z),int(n))
