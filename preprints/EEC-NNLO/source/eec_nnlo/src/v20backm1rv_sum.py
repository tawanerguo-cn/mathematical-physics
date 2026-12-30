"""Partial-fraction assembly of the fixed m=1 bare RV amplitude."""
from v20rfseven_guard import install
if __name__=='__main__':install(865)
import sympy as s
from v20input import colors,results
from collections import defaultdict
import json
def read(name):
    return json.loads((results/('v20back'+name+'.json')).read_text(encoding='utf8'))
def tab(name,what='terms'):
    return defaultdict(lambda:s.S.Zero,{tuple(k):s.sympify(v)for *k,v in read(name)[what]})
def combine(E2in=None):
    H=tab('m1rv_hardXY');T=tab('r1t');S=tab('r1s')
    W=tab('m1rv_catani');E3=tab('neg_beta3','rows')
    V={};E={};G={}
    for c in range(7):
        for p in range(-5,-1):
            A,B,C=[s.expand(H[c,p,j]+T[c,p,j])for j in (-1,-2,-3)]
            R=S[c,p];u=E3[c,p,0]
            i=s.expand(W[c,p,-1]-A-R)
            j=s.expand(W[c,p,-2]-B+i+2*R)if p<-2 else E2in[c,p]if E2in is not None else None
            if p<=-4:
                assert not s.expand(C+u-2*j+i+4*R-W[c,p,-3]),(c,p,C,u,j,i,R,W[c,p,-3])
            if p==-5:
                assert not s.expand(-3*u+3*j-i-8*R-W[c,p,-4]),(c,p,u,j,i,R,W[c,p,-4])
            E[c,p,-3]=u;E[c,p,-1]=i
            G[c,p]=s.expand(W[c,p,0]+A+B+C+i/2+u/8+R/3)
            if j is None:continue
            E[c,p,-2]=j
            V[c,p]=s.expand(G[c,p]+j/4)
            if p<-2 and E2in is not None:assert not s.expand(j-E2in[c,p]),(c,p,j,E2in[c,p])
    return V,E,G
def pack(T):
    return [[*k,str(v)]for k,v in sorted(T.items())if v]
def check(V):
    ref={-5:('-189/4','93/8','69/8',0,0,0,0),-4:(-10,'-51/8','19/6','-38/3',1,0,'-1/16')}
    B=tab('m1rv_Fff')
    for c in range(7):
        for p in (-5,-4):assert not s.expand(V[c,p]-s.sympify(ref[p][c])),(c,p,V[c,p])
    for (c,p),v in V.items():
        if c==5:assert not s.expand(v-B[c,p]),(p,v,B[c,p])
def save(E2in=None):
    V,E,G=combine(E2in)
    check(V)
    name='v20backm1rv_sum'if E2in is not None else 'v20backm1rv_high'
    out=dict(scope='n=0,m=1 bare RV at chi=1, b=-epsilon, Born dz. last column also reports V-E2/4.',colors=colors,terms=pack(V),neg=pack(E),withoutE2=pack(G))
    out['status']='Candidate subject to measured-soft mixed-ray cancellation, notably chi=-1/3 and chi=0. The b^-5,b^-4 terms match independent reconstruction. Fff is checked directly.'
    (results/(name+'.json')).write_text(json.dumps(out,indent=1)+'\n',encoding='utf8')
    return V,E,G
if __name__=='__main__':
    n=tab('neg','rows')
    E2in=defaultdict(lambda:s.S.Zero,{(c,p):v for (c,j,p),v in n.items()if j==2})
    save()
    V,E,G=save(E2in)
    print('V',pack(V))
    print('E2',pack({k:v for k,v in E.items()if k[-1]==-2}))
    print('V-E2/4',pack({k:v for k,v in G.items()if k[-1]==-2}))
