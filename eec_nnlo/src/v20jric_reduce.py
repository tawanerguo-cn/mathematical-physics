"""Batch the original 013715 i=1 inputs by detector, reusing the w,u,t recurrences."""
from v20jric import *
import contextlib,io,sys,json,gc
from itertools import combinations
from flint import fmpq_series as Series

class Fast(IEuler):
    @lru_cache(None)
    def pattern(self,stage,i,neg):
        # Matrices W^k M multiply the Taylor coefficients of
        # -b[(n+1)I+bW]^-1. W depends on the sign, not on the power n.
        M=self.M[stage];d=M[0].nrows()
        W=M[i]if neg else sum(M,Mat(d,d))
        tab=defaultdict(lambda:[Q(0)]*(NQ-1))
        for l,Z in enumerate(M):
            if l==i:continue
            D=Z
            for j in range(NQ-1):
                if not D:break
                for a,row in enumerate(D.tolist()):
                    for k,v in enumerate(row):
                        if v:tab[a,l,k][j]=v
                D=W*D
        return tab
    @lru_cache(None)
    def coeff(self,stage,i,n):
        out=defaultdict(list)
        coeffs=[Q(-1,n+1)**j for j in range(1,NQ)]
        for (a,l,k),v in self.pattern(stage,i,n<0).items():
            out[a].append((l,k,Series([0]+[q*x for q,x in zip(coeffs,v)],prec=NQ)))
        return out
    def clear(self):
        super().clear()
        self.pattern.cache_clear()

def reps():
    # Establish equivalence only by exact comparison of every full input coefficient.
    tables={};groups={}
    for c,e in low():
        items={(j,p,t,h,A):v for j in range(3)for p,t,h,A,v in fullterms(c,e,1,j)}
        assert len(items)==sum(len(list(fullterms(c,e,1,j)))for j in range(3))
        for k,M in tables.items():
            if k[1]!=e or set(M)!=set(items):continue
            q=next(iter(M));scale=items[q]/M[q]
            if scale.v.degree() or scale.u.degree():continue
            if all(not (items[p]-scale*M[p])for p in M):
                groups[k].append((c,scale.u[0]/scale.v[0]));break
        else:
            tables[c,e]=items;groups[c,e]=[(c,Q(1))]
    return groups
def path0(c,E,j):
    return results/('v20jric_'+c+'_'+'_'.join(map(str,E))+'_'+str(j)+'.json')
def single(R0,c,E,j,verbose=False):
    path=path0(c,E,j)
    if path.exists():return
    tic=time.time()
    with contextlib.redirect_stdout(sys.stdout if verbose else io.StringIO()):
        W=weight(c,E,j)
        X=first(R0,W)
        del W
        Y=grouped(1,R0,X,verbose)
        del X
        Z=grouped(2,R0,Y,verbose)
        del Y
    rows=[[int(k),g,list(map(str,v.coeffs()))]for (p,k,g),v in Z.items()if v.length()]
    valuation=min(next(q for q,t in enumerate(r)if Q(t))for k,g,r in rows)if rows else 8
    out=dict(c=c,E=E,j=j,det=2-j,valuation=valuation,rows=rows)
    path.write_text(json.dumps(out,separators=(',',':'))+'\n',encoding='utf-8')
    print('family',c,E,j,'rows',len(rows),'val',valuation,'secs',round(time.time()-tic,2),flush=True)

def run(js=(1,0,2)):
    W=reps()
    data=[[c,e,[[d,str(g)]for d,g in S]]for (c,e),S in W.items()]
    (results/'v20jric_reps.json').write_text(json.dumps(data,indent=1)+'\n',encoding='utf8')
    for j in js:
        R0=Fast(j)
        for c,E in W:
            single(R0,c,E,j)
        R0.clear();del R0;gc.collect()
if __name__=='__main__':run(tuple(map(int,sys.argv[1:]))or (0,2,1))
