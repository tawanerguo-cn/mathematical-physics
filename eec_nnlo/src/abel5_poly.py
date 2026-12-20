"""Regulated bare angular term and polynomial in s_ij at finite (L,J)."""
from abel5 import *
from phase_mom3 import ctx,F,evaluate,dump,read,transform,reduce_pair,mp
import time
def match(d,p):
    if not d:return True
    return any((u&d[0])==u and match(d[1:],p[:i]+p[i+1:]) for i,u in enumerate(p))

@lru_cache(None)
def dot(i,j):
    return sum((c*t for c,t in zip(dots(i,j),ctx(5).gens()) if c),ctx(5).constant(0))
@lru_cache(None)
def mass(h):return dot(h,h)/2

def poly(L=1,J=1):
    k=by_dimension(4)
    p=ctx(5).constant(0)
    for i,j,sign,mult,name,v in load()[0]:
        d=v[1:4]+v[5:]
        assert match(sorted(d,key=int.bit_count),SLOTS*2)
        num=sum(c*prod(dot(v[a],v[b]) for a,b in w) for c,w in k[name])
        rem=SLOTS*2
        for h in d:
            if h in rem:rem.remove(h)
            else:num*=sum((1-mass(h))**i for i in range(J))
        p+=sign*mult*num*prod(mass(h) for h in rem)
    p*=prod(sum((1-mass(h))**k for k in range(L))**2 for h in SLOTS)
    return p*F(1,4*192)

def run(L=1,J=1):
    assert L>=1 and J>=1
    start=time.time()
    p=poly(L,J)
    print('poly',len(p),'seconds',time.time()-start,flush=True)
    (ROOT/f'results/abel5_poly{L}{J}.json').write_text(json.dumps(dict(terms=[[list(map(int,m)),int(c.p),int(c.q)] for m,c in p.to_dict().items()]),separators=(',',':'))+'\n')
    data=dict(L=L,J=J,unit='coefficient of a^3 C_F^3, Born-normalized, q qbar ggg only, polynomial regulators')
    for name,i,j,w in [('QQ',0,1,1),('QG',0,2,6),('GG',2,3,3)]:
        m=reduce_pair(p,5,i,j)
        rows=transform(m*w,5)
        data[name]=dump(rows)
        print(name,len(m),len(rows),'seconds',time.time()-start,flush=True)
        (ROOT/f'results/abel5_angles{L}{J}.json').write_text(json.dumps(data,separators=(',',':'))+'\n')
    mp.dps=65
    data['z']={}
    for z in (ROOT/'data/nine_z.txt').read_text().split():
        y={g:evaluate(read(data[g]),z) for g in ['QQ','QG','GG']}
        y['total']=sum(y.values())
        data['z'][z]={g:mp.nstr(t,34) for g,t in y.items()}
        print(z,mp.nstr(y['total'],15),flush=True)
    (ROOT/f'results/abel5_angles{L}{J}.json').write_text(json.dumps(data,separators=(',',':'))+'\n')
if __name__=='__main__':
    import sys,resource
    run(*map(int,sys.argv[1:]))
    print('peak RSS KiB',resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
