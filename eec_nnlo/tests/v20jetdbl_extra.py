"""Checks of the double-pole sector independent of the final assembler."""
from v20jetdbl_cut import *
from v20jetdbl_cross import identity,gram,residues
from v20jetdbl_all import load
from v20jetdbl_lower import dump
from v20jetdbl_shift import extended,compute_tag
from v20jetdbl_signed import setup,finish
from v20mzv import MZV
from v20stage import pp,zero as matzero
import sympy as sy,json,sys

def check_split():
    # Evaluate the pinched and original expressions before any angular integrations.
    T=read();K,counts=split(T)
    for xx,edges,b0 in [((2,3,5,7),(2,5,7,11,13),Q(1,5)),((7,3,4,8),(9,4,11,6,5),Q(-2,7))]:
        x,y,r,s=map(Q,xx);e,f,g,h,m=map(Q,edges)
        A=x*y+x*r*e+y*r*g
        B=x*y+x*s*f+y*s*h
        H=A+B-x*y+r*s*m
        W={7:A,11:B,15:H};L={7:x+y+r,11:x+y+s}
        def term(I,J,X,D,j):
            return b0**j*prod(Q(t)**u for t,u in zip(xx+edges,tuple(X)+tuple(D)))/prod(W[i]for i in I)/prod(L[i]for i in J)
        raw=Counter();new=Counter()
        for (k,J),rows in T.items():
            for c,j,X,D,n,d in rows:
                if sum(int(t<0)for t in D)==2:raw[c]+=Q(n,d)*term((7,11)+(15,)*k,J,X,D,j)
        for (I,J,X,D,c,j),v in K.items():new[c]+=v*term(I,J,X,D,j)
        assert new==raw,(new,raw)
        G=gram()(x,y,r,s,A,B,H,g,f,b0)
        assert G==4*r*r*s*s*x*x*y*y*(e*f-e*(1+f-h)**2/4-f*(1+e-g)**2/4-(e+f-m)**2/4+(1+e-g)*(1+f-h)*(e+f-m)/4)
        Wnum=identity()(x,y,r,s,A,B,H,g,f,b0)
        lhs=2*Wnum/(x*y*r*s*(r+y)*A*B*H*H*g*f)
        L[6]=y+r
        rhs=sum(v*term(I,J,X,D,j)for (I,J,X,D,c,j),v in residues().items())
        assert lhs==rhs
    return dict(rows=sum(counts.values()),pinches=len(K),checks=2)

def check_top():
    C=Ctx.get(('x','y','r','s','bb'));x,y,r,s,b=C.gens()
    T=x+y+r+s;E=x+y+r
    cut=group(split(read())[0])['top']
    for c in range(3):
        for pair in [(2,3),(1,2)]:
            P=C.constant(0)
            for (I,p,J),rows in cut.items():
                if pair!=p:continue
                assert I==(7,11,15)
                for color,j,X,D,n,d in rows:
                    if color!=c:continue
                    assert min(X)>=-1 and max(D)==0
                    P+=Q(n,d)*b**j*prod(w**a for w,a in zip((x,y,r,s),(X[0],X[1],X[2]+1,X[3]+1)))*E**(1-len(J))
            assert not P%E
            P=P//E
            if pair==(2,3):
                Z=P.compose(x,y,s,r,b)
                assert P+Z==2*[Q(1),Q(-3,2),Q(1,2)][c]*(1+b)*(b**3-3*b*b+4*b+4)*x*x*T
            else:assert P==[1,-2,1][c]*(1+b)**3*x*y*T
    return True
def flatness():
    for tag in [5,10]:
        D,C,F=extended(MZV(7),tag)
        for point in [(1,2,3,4),(2,5,1,7)]:
            X=(*point,*([1]*8))
            def piece(f,i):return Q(pp(f).derivative(i)(*X),pp(f)(*X))
            V=[sum((piece(f,i)*M for f,M in D.items()),matzero(5))for i in range(4)]
            assert all(V[i]*V[j]==V[j]*V[i]for i,j in combinations(range(4),2))
    return True
def swapped():
    ctx.cap=14
    report={}
    for J in [(),(7,)]:
        V=finish(*setup(J,True))
        old=load('signed_'+str(len(J)))['b']
        assert all(not sy.expand(x-sy.sympify(old.get(str(k),'0')))for k,x in V.items())
        report[str(J)]=True
    dump('signed_check',report)
def shifted():
    report={}
    for tag in [10,5]:
        V=compute_tag(tag,(1,0,2,3),True)
        old=load('cross_'+str(tag))
        assert V==old
        report[str(tag)]=V
        dump('shifted_check',report)
if __name__=='__main__':
    if 'signed'in sys.argv:swapped()
    elif 'shifted'in sys.argv:shifted()
    else:
        report=dict(split=check_split(),top=check_top(),flat=flatness())
        print(report);dump('cut_checks',report)
