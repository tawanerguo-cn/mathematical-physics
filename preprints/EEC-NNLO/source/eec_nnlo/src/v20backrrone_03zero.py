"""The two free exterior axes in the one-pole mirror correction."""
from v20rfseven_guard import install
if __name__=='__main__':install(854)
from v20backrrone_jet0 import *
from v20backrrone import results,json,sys,time
from v20input import colors
from v20backrrone_gamma import spins
from itertools import permutations
@cache
def B(j,p,a,d):
    return gam(1,((j,0,a),(-j-p,2,-a-d)),((-p,2,-d),))
@cache
def choose(k,n,d):
    T={0:one}
    for i in range(n):
        T=times(T,{0:(-k-1-i-2*b)/(i+1),1:d*b/(i+1)})
    return T
@cache
def G(x,y,i,j):
    return gam(1,((1+x,1,i),(1+y,1,j),(-x-y-1,-1,-i-j)),
        ((-x,0,-i),(-y,0,-j),(2+x+y,2,i+j)))
@cache
def H(u,v,i,j):
    return gam(1,((1+u,1,i),(2+v,2,j),(-2-u-v,-2,-i-j)),
            ((-u,0,-i),(-v-1,-1,-j),(3+u+v,3,i+j)))
@cache
def beta2(k,u,v,p,q,l,r,a,c,w1,w3):
    return times(B(u,p,a,w3),B(v,q,c,-w1),choose(k,l,w3),choose(k,r,-w1))
@cache
def delta(z,m,x,y,c,h):
    D=times(G(x,y,-h,-h-c),H(z,m,-h,-2*h-c))
    R=times(G(x,y,0,-c),H(z,m,0,-c))
    assert val(D,0)==val(R,0)
    return {j:(val(D,j)-val(R,j))/h for j in range(1,4)}

def raw(k):
    return json.loads((results/f'v20backrrone_src03_{k}.json').read_text('utf8'))

def prep():
    tab=defaultdict(P)
    for k in (3,2):
        for col,h,l,r,cf in raw(k):
            x,z,y,g,t,j,u,v,p,q=h
            y-=v
            num=P([Q(s)for s in cf])
            for (dz,ds,dx,dy),a in spins(g,j,t):
                w=P(a.coeffs())
                if w[4]:w[5]=-2*w[4]
                tab[k,col,z+dz,x+y+ds,x+dx,y+dy,u,v,p,q,l,r]+=cut(w*num)
    return {k:p for k,p in tab.items()if p}

def evaluate(T):
    for f in (B,G,H,delta,beta2):f.cache_clear()
    R=defaultdict(P)
    outer=gam(0,(),((2,1,0),))[0]
    for w1,w2,w3 in permutations((-2,3,-1)):
        h=-w2;a=w1-w2;c=w2-w3
        for (k,col,z,m,x,y,u,v,p,q,l,r),cf in T.items():
            D=delta(z,m,x,y,c,h)
            if not any(D.values()):continue
            A=beta2(k,u,v,p,q,l,r,a,c,w1,w3)
            R[k,col]+=cut(cf*sum((D[j]*val(A,1-j)for j in D),P([])))
    return {(k,j):cut(R[k,j]*outer/24)for k in (2,3)for j in range(7)}
def solve():
    T=prep()
    print('count',len(T),flush=True)
    D=[];start=time.monotonic()
    for p in points:
        setpoint(*p)
        D.append(evaluate(T))
        print(p,round(time.monotonic()-start,1),flush=True)
    return [[k,colors[c],j-5,0,str(value([V[k,c][j]for V in D]))]for k in (2,3)for c in range(7)for j in range(6)]

if __name__=='__main__':
    R=solve()
    (results/'v20backrrone_03zero.json').write_text(json.dumps(R,indent=1)+'\n',encoding='utf8')
