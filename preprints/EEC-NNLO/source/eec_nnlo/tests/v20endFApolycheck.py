"""Compare polynomial and sparse ray reductions on physical coefficient rows."""
from v20endFApoly import *
from v20endFAred import fast

def compare(idx,case,color):
    Z,S,keys=systems(case,idx==62)
    R=raw(idx,color,case)
    T=split(case,idx,R,S)
    key,X=next(iter(T.items()))
    Q0=Mat(cap,1)
    Q0[0,0]=1
    for W,D in ((X,S[0][0]),({key:Q0},S[1][0])):
        J=(1,4,D[1].j,D[0].j)
        for h,L in enumerate(D):
            U=Layer(L,J)
            V=U.collect(W)
            H=U(V)
            B=fast(W,L)
            K,A,F=U.output
            ref=defaultdict(lambda:K.constant(0))
            base=[min(z)for z in zip(*B)]
            def monomial(d):
                return prod((f**(i-j)for i,j,f in zip(d,base,A)),start=K.constant(1))
            for d,m in B.items():
                z=monomial(d)
                for u,row in enumerate(m.tolist()):
                    for j,c in enumerate(row):
                        if c:ref[j]+=z*c*K.gens()[-1]**u
            ref={k:v for k,v in ref.items() if v}
            print(h,L.j,len(H),len(ref),flush=True)
            for j,(d,p)in H.items():
                common=tuple(min(k,l)for k,l in zip(d,base))
                q1=prod((f**(k-i)for f,k,i in zip(A,d,common)),start=K.constant(1))
                q2=prod((f**(k-i)for f,k,i in zip(A,base,common)),start=K.constant(1))
                diff=p*q1-ref.get(j,0)*q2
                if diff:
                    print('error',j,min(int(m[-1])for m in diff.monoms()),str(diff)[:120],flush=True)
                    break
            J=J[:-1]
            W=B
if __name__=='__main__':compare(60,1,4)
