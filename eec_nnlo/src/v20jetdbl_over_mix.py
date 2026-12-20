"""The no-W 012,023 sectors. Extend the common three-particle kernel to m=3."""
from v20jetmix import primary,tensor,leg,Poly,b,product
from v20jetmix_reduce import reduce_all
from v20jetmix_exact import *
from v20jetdbl_over import read as raw
@lru_cache(None)
def amplitude(m,e):
    if m<3:
        return [(i,t,y,r,u,v,p*(2-b))for i,t,y,r,u,v,p in primary(m,e)]
    assert m==3
    if e:
        assert e==1
        return ([(i,t+1,y,r-1,u,v,-p)for i,t,y,r,u,v,p in amplitude(m-1,0)]+
                [(i,t+1,y-1,r,u,v,-p)for i,t,y,r,u,v,p in amplitude(m,0)])
    T=[]
    for i,t,y,r,u,v,p in primary(m-1,0):
        T.append((i,t,y+1,r-1,u+1,v,p*(4*b-3)))
        T.append((i,t,y+2,r,u,v,p*(6-8*b)))
    for i,t,y,r,u,v,p in primary(m-2,0):
        T.append((i,t,y+2,r-2,u+2,v,p*(3*b-1)))
    return T

def reduce():
    T=defaultdict(Poly);rows=0
    for (I,p,J),V in raw().items():
        if I!=(7,13):continue
        rows+=len(V)
        for j,(a,r,y,z),D,w,_ in V:
            for m,e,l,k,q in tensor(D):
                for (i,t,u,A,F,G,c),(rev,v,h,C,H,L,f)in product(amplitude(m,e),leg(l,k)):
                    key=(a+t+v+1,y+u+h,r+A+2,0,F,G,z+C+1,H,L,-5)
                    T[rev<0,((),4),2*i+abs(rev),key]+=c*q*f*Poly([0]*j+[w])
    T={k:v for k,v in T.items()if v}
    print('raw',rows,'reduced',len(T),flush=True)
    A=reduce_all(T,verbose=True)
    rec=[(o,J,c,k,list(map(str,v.coeffs())))for (o,J,c,k),v in sorted(A.items())]
    (results/'v20jetdbl_over_mix_rows.json').write_text(json.dumps(rec,separators=(',',':'))+'\n',encoding='utf8')
    return rec
def solve0(rec):
    G=periods(N)
    total=[O]*(N+1)
    for opp in (True,False):
        R=transport(opp,G,rec)
        print('transport',opp,flush=True)
        d=len(R[0][0])
        for side,J,c,i,poly in rec:
            if side!=opp:continue
            r,z=divmod(i,d)
            for j,v in enumerate(poly):
                if Q(v):
                    for k in range(N+1-j):total[j+k]+=R[r][k][z]*Q(v)
    pref=mul(gamma_ratio((2,-2,-1),(1,1)),[4 if k%2==0 else 0 for k in range(N+1)],
             [s.Rational(1,2**(k+1))for k in range(N+1)])
    A=mul([decode(v)for v in total],pref)
    assert all(not x.free_symbols for x in A)
    out={'I':[7,13],'b':{str(i-5):str(z)for i,z in enumerate(A)if z}}
    print(out)
    (results/'v20jetdbl_over_mix.json').write_text(json.dumps(out,indent=1)+'\n',encoding='utf8')
    return out
if __name__=='__main__':
    import sys
    if 'again' in sys.argv:V=json.loads((results/'v20jetdbl_over_mix_rows.json').read_text(encoding='utf8'))
    else:V=reduce()
    solve0(V)

