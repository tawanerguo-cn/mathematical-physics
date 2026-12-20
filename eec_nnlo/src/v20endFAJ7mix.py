"""012,023 remainder after removing W, with a single J7 denominator."""
from v20jetmix import primary,tensor,leg,Poly,product
from v20jetmix_reduce import reduce_all
from v20jetmix_exact import *
from v20endFAJ7red import read as records

def extprimary(m,e):
    if (m,e)!=(-1,-1):return primary(m,e)
    # Q=D+R/Y+R E/t. D/(E Q)=1/E-R/(Y E Q)-R/(t Q).
    # The spectator measure still includes D^b. Thus <D^b/E>=Z/3,
    # using the adjacent exponents of the massless two-point integral.
    A=[(i,t,y-1,r+1,u,v,-p)for i,t,y,r,u,v,p in primary(0,-1)]
    B=[(i,t-1,y,r+1,u,v,-p)for i,t,y,r,u,v,p in primary(0,0)]
    return A+B+[(0,0,0,0,0,0,Poly([Q(1,3),Q(-1,3)]))]

def project():
    T=defaultdict(Poly)
    for c in (0,1,2):
        for (I,p,J),V in records(c).items():
            if I!=(7,13):continue
            assert J==(7,)
            for j,(a,r,y,z),D,w,_ in V:
                for m,e,l,k,q in tensor(D):
                    for (i,t,u,A,F,G,h),(rev,v,o,C,H,L,f)in product(extprimary(m,e),leg(l,k)):
                        key=(a+t+v+1,y+u+o,r+A+2,-1,F,G,z+C+1,H,L,-5)
                        T[rev<0,(J,c),2*i+abs(rev),key]+=h*q*f*Poly([0]*j+[w])
    A=reduce_all({k:v for k,v in T.items()if v},verbose=True)
    return [(o,J,c,i,list(map(str,v.coeffs())))for (o,J,c,i),v in sorted(A.items())]

def solve0(rec):
    G=periods(N)
    total={c:[O]*(N+1) for c in (0,1,2)}
    for opp in (True,False):
        R=transport(opp,G,rec)
        print('transport',opp,flush=True)
        d=len(R[0][0])
        for side,J,c,i,poly in rec:
            if side!=opp:continue
            r,z=divmod(i,d)
            for j,v in enumerate(poly):
                if Q(v):
                    for k in range(N+1-j):total[c][j+k]+=R[r][k][z]*Q(v)
    pref=mul(gamma_ratio((2,-2,-1),(1,1)),[4 if k%2==0 else 0 for k in range(N+1)])
    out={}
    for c,H in total.items():
        A=mul([decode(v)for v in H],pref)
        assert all(not x.free_symbols for x in A)
        out[c]={'I':[7,13],'b':{str(i-5):str(z)for i,z in enumerate(A)if z}}
    print(out)
    (results/'v20endFAJ7mix.json').write_text(json.dumps(out,indent=1)+'\n',encoding='utf8')
    return out
if __name__=='__main__':solve0(project())
