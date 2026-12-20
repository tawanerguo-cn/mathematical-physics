"""RR m=2 coefficients in Mellin, x and physical z series conventions."""
import json,sympy as s
from v20rpair import results,rays
from v20rvjet_rat import gamma,reg
from v20input import colors
from collections import Counter
b=s.Symbol('b')
def A(n,method='schur'):
    out={};extra='' if method=='raw'else '_'+method
    for k,c in enumerate(colors):
        V={p:s.S.Zero for p in range(-6,1)}
        for sev in range(2):
            file=results/f'v20rpair_{n}{extra}_part{k}_{sev}.json'
            if not file.exists():
                assert k==5 or (k==6 and sev and n==2)or n==1,file
                continue
            for m,v in json.loads(file.read_text()).items():V[int(m)]+=s.sympify(v)
        out[c]={p:s.expand(x)for p,x in V.items()}
    return out
def multiply(D,q):return {k:s.expand(sum(D.get(k-i,0)*u for i,u in enumerate(q)))for k in range(-6,1)}
def mellin_to_x(n):
    v,g=gamma([(n+3,7)],[(n,3),(3,4)])
    T=reg(g);x=v.series(6)
    return [sum(x.get(i-j,0)*u for j,u in enumerate(T))for i in range(7)]
def inverse_scale():
    from v20rvjet_rat import b as vb
    v,g=gamma([(1,1),(3,4)],[(3,2)])
    T=reg(g);x=(v*2*(1+vb)).series(6)
    return [sum(x.get(i-j,0)*u for j,u in enumerate(T))for i in range(7)]
def build(maxn):
    rr=list(rays())
    out={'cut':'RR','m':2,'scheme':'a^3, Born, b=-epsilon, mu=Q',
         'rays':len(rr),'cluster_by_third_label':dict(Counter(c for i,c,l in rr)),
         'x':'G3 x^eta (1+x)^(-J) Q_{m=2}(x,b) = sum x^(n+3b) X_n',
         'residue':'A_n = B(n+3b,J) X_n; pole at alpha = 2-n-2b',
         'z':'E_{m=2}(z,b) = sum z^(n-3+2b) Z_n',
         'bare':'Q_{m=2}(x,b) = sum x^(p+b) Q[p], p=n-3. No G3 or (1+x)^(-J).',
         'Q':{},'powers':{}}
    prev={}
    for n in range(1,maxn+1):
        method='raw' if n<3 or not (results/f'v20rpair_{n}_schur_part0_0.json').is_file() else 'schur'
        D=prev[n]=A(n,method)
        if n==2 and (results/'v20rpair_2_schur_part4_1.json').exists():
            assert D==A(n,'schur')
            out['independent_schur_verified']=True
        V=out['powers'][n]={}
        x=mellin_to_x(n)
        for c,T in D.items():
            pol=s.expand(sum(sum(prev[j][c][k]*b**k for k in range(-6,1))*
                                  s.rf(j+2*b,n-j)/s.factorial(n-j)for j in range(1,n+1)))
            V[c]={'A':T,'X':multiply(T,x),'Z':{k:pol.coeff(b,k)for k in range(-6,1)}}
    gamma0=inverse_scale()
    for n in range(1,maxn+1):
        L=out['Q'][n-3]={}
        for c in colors:
            poly=s.expand(sum(s.ff(3+4*b,n-j)/s.factorial(n-j)*sum(b**k*w for k,w in out['powers'][j][c]['X'].items())for j in range(1,n+1)))
            L[c]=multiply({k:poly.coeff(b,k)for k in range(-6,1)},gamma0)
    (results/'v20rpair.json').write_text(json.dumps(out,indent=2,default=str)+'\n',encoding='utf8')
    return out
if __name__=='__main__':
    import sys
    build(int(sys.argv[1]))
