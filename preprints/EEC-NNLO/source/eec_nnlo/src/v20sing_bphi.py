"""Exact azimuth reduction of the q qbar pair of the BDK singlet cut.
The ring in saved files is (u=h/t, X=x/t, q=g/t^2, t)."""
from v20sing_g import Rat,ring,Q,one,split,variable,write_term,description,root,save,load,add,reduce
from v20four_k import unpack
from v20four_reduction import encode
def write_term(r):return [encode(r.num),encode(r.den)]
from collections import Counter,defaultdict
from functools import lru_cache
import gzip,json,time,sys

def azimuth():
    tab=json.load(gzip.open(root/'results/sbox3.json.gz','rt'))
    a,u,X,q,t=ring.gens()[:5]
    Y=1+q-X;v=t*t*q;e=(1-t)*(1-t*q)
    x=t*X;y=t*Y;s=x+y;h=t*u;j=s-h
    A=x-v;B=y-v;L=t*(1-q);D=L**2
    H=h*j-v
    Ds=dict(v=v,e=e,w=one,p=A+e,q=B+e,r=h,u=j,H=H,D=D)
    M=(A+B)*A-2*v*e
    mean=(Rat(A*D-(s-2*h)*M,2*D)).reduce()
    square=(mean**2+Rat((D-(s-2*h)**2)*(A**2*D-M**2),8*D**2)).reduce()
    aa=[a,A-a,h-v-a,y-h+a]
    peaks=[0*a,A,h-v,h-y]
    jumps=[A*(h-v)-v*e,A*(j-v)-v*e,B*(h-v)-v*e,B*(j-v)-v*e]
    def shift(P):
        return ring.from_dict({tuple(i[1:])+(0,):c for i,c in P.terms()})
    result={}
    for name,(n,d) in tab.items():
        if name=='lnw':continue
        P=ring.from_dict({tuple(w[:6])+(0,)*5:Q(*w[6:]) for w in n})
        Z=P.compose(v,*aa,e,*ring.gens()[6:])
        Q0,R0=divmod(Z,aa[0]*aa[1]*aa[2]*aa[3])
        assert Q0.degrees()[0]<=2 and R0.degrees()[0]<=3
        def coeff(F,m):
            return ring.from_dict({(0,)+tuple(i[1:]):c for i,c in F.terms()if i[0]==m})
        pol=coeff(Q0,0)+mean*coeff(Q0,1)+square*coeff(Q0,2)
        # Strip abcd and coefficient-independent denominators.
        den=one
        for k,i in d.items():
            if k in 'abcd':assert i==1
            else:den*=Ds[k]**i
        def residue(i):
            U=peaks[i]
            num=R0.compose(U,*ring.gens()[1:])
            div=one
            for j,l in enumerate(aa):
                if i!=j:div*=l.compose(U,*ring.gens()[1:])
            # Collinear cancellation is a polynomial identity in every coefficient.
            r,w=divmod(num,jumps[i])
            assert not w,(name,i)
            return Rat(L*r,div).reduce()
        ra,rb,rc,rd=map(residue,range(4))
        base=(pol+ra+rb+rc+rd).reduce()
        vals=[]
        for c in (base,ra,rb,rc,rd):
            s=(c/Rat(den)).reduce()
            vals.append(Rat(shift(s.num),shift(s.den)))
        # Relabeling of h <-> s-h and X <-> Y is checked below.
        print(name,*(len(v.num)for v in vals),flush=True)
        result[name]=vals
    return result

u,X,q,t=map(Rat,ring.gens()[:4])
Y=1+q-X;v=t*t*q;e=(1-t)*(1-t*q);s=t*(1+q);L=t*(1-q)
h=t*u;j=s-h
W=(q*(1-t*Y)/(X-t*q)).reduce()
def verify(C):
    def equiv(r,f,U,K):
        P=(U.num,K.num,*ring.gens()[2:])
        return r.num.compose(*P)*f.den==r.den.compose(*P)*f.num
    for key,(base,ra,rb,rc,rd) in C.items():
        rev=key[:-2]+{'r':'u','u':'r'}[key[-2]]+key[-1]if key.startswith('L')else {'Br':'Bu','Bu':'Br','lnr':'lnu','lnu':'lnr'}.get(key,key)
        assert equiv(ra,rc,u,Y),(key,'quarks')
        assert equiv(rb,rd,u,Y),(key,'quarks')
        assert equiv(base,base,u,Y)
        assert equiv(ra,C[rev][2],1+q-u,X),(key,'gluon')
        assert equiv(base,C[rev][0],1+q-u,X)
        # Simple poles u=X or u=Y are outside the cap and cancel on the baseline.
        for R in (X,Y):
            assert base.den.compose(R.num,*ring.gens()[1:])
        assert ra.den.compose(X.num,*ring.gens()[1:])

def read():
    return {k:[unpack(n,d) for n,d in row] for k,row in load('bphi').items()}
if __name__=='__main__':
    t0=time.perf_counter()
    C=azimuth()
    verify(C)
    save('bphi',{k:[write_term(v)for v in r] for k,r in C.items()})
    print('seconds',time.perf_counter()-t0)

