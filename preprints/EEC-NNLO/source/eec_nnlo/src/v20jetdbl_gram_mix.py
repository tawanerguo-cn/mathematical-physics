"""W-free mixed-mass remnants of the m3=-1 three-color Gram descent."""
from v20jetdbl_over_mix import *
from v20endFASred import read as grams

def reduce():
    T=defaultdict(Poly);rows=0
    for c in range(3):
        for (I,p,J),V in grams(c).items():
            if I!=(7,13):continue
            rows+=len(V)
            for j,(a,r,y,z),D,w,_ in V:
                for m,e,l,k,q in tensor(D):
                    for (i,t,u,A,F,G,C0),(rev,v,h,C,H,L,f)in product(amplitude(m,e),leg(l,k)):
                        key=(a+t+v+1,y+u+h,r+A+2,0,F,G,z+C+1,H,L,-5)
                        T[rev<0,((),c),2*i+abs(rev),key]+=C0*q*f*Poly([0]*j+[w])
    T={k:v for k,v in T.items()if v}
    print('raw',rows,'reduced',len(T),flush=True)
    A=reduce_all(T,verbose=True)
    rec=[(o,J,c,k,list(map(str,v.coeffs())))for (o,J,c,k),v in sorted(A.items())]
    (results/'v20jetdbl_gram_mix_rows.json').write_text(json.dumps(rec,separators=(',',':'))+'\n',encoding='utf8')
    return rec
def solve0(rec):
    G=periods(N)
    total=[[O]*(N+1)for c in range(3)]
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
    pref=mul(gamma_ratio((2,-2,-1),(1,1)),[4 if k%2==0 else 0 for k in range(N+1)],
             [s.Rational(1,2**(k+1))for k in range(N+1)])
    out={}
    for c in range(3):
        A=mul([decode(v)for v in total[c]],pref)
        assert all(not x.free_symbols for x in A)
        out[c]={'records':sum(len(v)for (I,p,J),v in grams(c).items()if I==(7,13)),'b':{str(i-5):str(z)for i,z in enumerate(A)if z}}
        print(c,out[c],flush=True)
    (results/'v20jetdbl_gram_mix.json').write_text(json.dumps(out,indent=1)+'\n',encoding='utf8')
    return out
if __name__=='__main__':
    import sys
    if 'again' in sys.argv:V=json.loads((results/'v20jetdbl_gram_mix_rows.json').read_text(encoding='utf8'))
    else:V=reduce()
    solve0(V)

