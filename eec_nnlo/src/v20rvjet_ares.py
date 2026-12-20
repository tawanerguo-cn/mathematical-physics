"""Residues of the true unit exponent at the ends of the remaining a integral."""
from v20rvjet_d2 import *
from v20jpent_finala import Integrals,partial,column,plus,roots
from v20jpent_seed import boundary
def residues(T,I,check=False):
    tab=defaultdict(lambda:Mat(8,I.n))
    for (powers,k),v in T.items():
        p=[0]*4
        pref=Q(1)
        for ix,n in powers:
            if n:
                z=I.names[str(P[ix])];p[z]+=n
                if z==3:pref*=Q(2)**n
        for ij,g in partial(tuple(p)).items():
            for h,x in enumerate(v.coeffs()):
                if x and h<8:tab[ij][h,k]+=x*g*pref
    side=[[],[]]
    for (i,n),U in tab.items():
        if n>=0 or n==-1:side[1].append((U,I.edge(True,n+1)))
        if n<0 and i==0:side[0].append((U,I.edge(False,-n-1)))
    for j,L in enumerate(side):
        vals=[[]for k in range(8)]
        for U,V in L:
            for m,G in enumerate(V):
                for c,w in G.items():
                    q=U*w
                    for k in range(8-m):
                        if q[k,0]:vals[k+m].append(c*s.Rational(str(q[k,0])))
        out=[s.expand(s.Add(*row)) for row in vals]
        if check:
            assert shape(T)[1]+I.cap>=7
            assert not any(out),(j,out)
        print('endpoint',j,out[:8 if check else 5],flush=True)
if __name__=='__main__':
    G=chain2();T=load(G[-1]);Y=boundary(3,G,6);I=Integrals(G,Y);residues(T,I,True)

