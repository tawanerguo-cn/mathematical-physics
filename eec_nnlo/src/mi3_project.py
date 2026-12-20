"""PG tensor projection and beta integrations. Uses exact integer data of mi3_trace."""
from mi3_trace import *
from math import comb
# R C E J m a 1-a tau 1-tau beta 1-beta Cprime
def combine(p,q):return tuple(a+b for a,b in zip(p,q))
def vec(**kw):return tuple(kw.get(c,0) for c in 'RCEJmaAtTbBw')
class P(dict):
    def __mul__(self,other):
        if isinstance(other,int):return P({k:other*c for k,c in self.items()})
        a=Counter()
        for i,c in self.items():
            for j,d in other.items():a[combine(i,j)]+=c*d
        return P({i:c for i,c in a.items() if c})
    def __add__(self,other):
        a=Counter(self);a.update(other)
        return P({i:c for i,c in a.items() if c})
    def __sub__(self,other):return self+other*(-1)
one=P({vec():1})
R,C,E,J,m,a,A,t,T,b,B,w=[P({vec(**{k:1}):1}) for k in 'RCEJmaAtTbBw']
# x,y along N and j. Terms proportional to w are averaged after multiplication.
x={1:a,2:A*t,3:A*T}
y={1:A*B,2:T*b+t*a*B+w*2,3:t*b+T*a*B-w*2}
q={(1,2):t*B+T*a*b+w*2,(1,3):T*B+t*a*b-w*2,(2,3):A*b}
@lru_cache(None)
def angular(v):
    inner=one
    outside=[]
    for index in v:
        i,j=PAIRS[index]
        if i==0:
            if j==4:inner=inner*R
            else:outside.append(j)
        elif j==4:inner=inner*J*x[i]
        else:inner=inner*m*q[i,j]
    base=inner
    for l in outside:base=base*(C*x[l]+E*y[l])
    assert len(outside)<=2
    if len(outside)==2:
        i,j=outside
        corr=inner*C*E*(x[i]*y[j]+x[j]*y[i]-q.get((i,j),P()))
    else:corr={}
    # corr multiplied by 1/(1-epsilon)
    items=Counter()
    for rank,data in enumerate([base,corr]):
        for v,c in data.items():
            n,odd=divmod(v[-1],2)
            if odd:continue
            u=combine(v,vec(a=n,t=n,T=n,b=n,B=n,w=-2*n))
            items[rank,n,u]+=c
    return [(j,i,m,c) for (j,i,m),c in items.items() if c]

def collect(rows,den):
    d=Counter(den)
    sh=vec(R=-d['R'],J=-d['k']-d['l']-d['h'],m=-d['m']-d['s'],b=-d['s'],
            A=-d['s']-d['l']-d['h']-d['t'],a=-d['k'],t=-d['l'],T=-d['h'])
    coeff=Counter()
    for power,word,value in rows:
        for rank,n,v,s in angular(tuple(word)):
            r,c,e,j,mu,ia,iA,it,iT,ib,iB,unused=combine(sh,v)
            assert unused==0
            g=e+mu-ib-iB
            assert (g>=0 or not d["t"] or g==-1 and d["t"]==1)
            ax=r+c+e;bx=r+e+j+mu-d['Q']-d['t']
            for ny in range(max(0,g)+1):
                iv=r+j;iy=ib+ny;iw=iB+max(0,g)-ny
                # a, tau, y, w beta factors.
                basis=(rank,n,power,r+e,c,ax,bx,ia,iA,it,iT,iv,iy,iw,d['t'],min(g,0))
                coeff[basis]+=s*value*comb(max(0,g),ny)
    return [(list(k),n) for k,n in sorted(coeff.items()) if n]

FILE=ROOT/'results/mi3_project.json'
def write_project():
    first=load()
    data={}
    for name,rows in first.items():
        f,g=name.split('_');den=DIA[f][-1]+DIA[g][-1]
        data[name]=collect(rows,den)
    print('beta terms',sum(map(len,data.values())))
    vals=[t for obj in data.values() for t,c in obj]
    print([(min(xs),max(xs)) for xs in zip(*vals)])
    FILE.write_text(json.dumps(dict(columns='rank,ncos,Dpower,zpower,1-zpower,xA,xB,aA,aB,tauA,tauB,v,y,w,Lden,neg',pairs=data),separators=(',',':'))+'\n')

if __name__=='__main__':write_project()
