"""Audit unshifted poles in the crossed harmonic charts before reduction."""
from v20fan import dd
import numpy as np
from v20endFApoleang import alphabet,connections,raw,fkey,groups,MZV
from v20endFAang import initial_rows
from v20endFAcore import start,factors

def maps(case):
    if case==4:
        F=factors()
        D,C=start(MZV(3))
        axes=5
        M=[D[fkey(i)]for i in F]
    else:
        F=alphabet(case)
        D=connections(case,MZV(3),True)
        axes=6
        M=[]
        for f in F:
            k=fkey(f)
            a=D[0][0].get(k)
            b=D[1][0].get(k)
            if a is None:
                from v20stage import zero
                a=zero(2)
            if b is not None:
                from v20stage import eye
                a+=eye(2)*b[0,0]
            M.append(a)
    sup=[np.array([[int(h[i])for i in range(axes)]for h,v in f.terms()],dtype=np.int64)for f in F]
    parts=[u for u in sup if len(u)>1]
    I=np.eye(len(parts),dtype=np.int64)
    T=np.vstack([np.c_[p,np.tile(I[i],(len(p),1))]for i,p in enumerate(parts)])
    V=dd(T)[:,:axes]
    V=V[V.any(axis=1)]
    B=np.array([np.min(V@q.T,axis=1)for q in sup]).T
    C=np.array([[[int(m[i,j])for j in range(m.ncols())]for i in range(m.nrows())]for m in M])
    return V,B,np.einsum('ij,jkl->ikl',B,C)

def inspect(case,colors=(0,1,2,4)):
    from v20endFAmain import table
    V,B,C=maps(case)
    table()
    print(case,'rays',len(B),flush=True)
    for col in colors:
        terms=[]
        if case==4:
            for i in (60,61,62,63,1060,1062,1063):
                T,_=initial_rows(i,col)
                if T:terms.append((i,T))
        else:
            for i in (60,62,63,762):
                T=raw(i,col,case)
                if T:terms.append((i,T))
        bad={}
        for j,m in enumerate(C):
            if all(np.diag(m)):continue
            R=[]
            for i,T in terms:
                z0=[(g,sum(v)+sum(h*k for h,k in zip(B[j],d)))for g,d in T for v in [V[j]]]
                for g in range(m.shape[0]):
                    hit=min((v for k,v in z0 if k==g),default=100)
                    if hit<=0 and (m[g,g]==0 or (m[0,0]==0 and any(m[g,:g]))):
                        R.append((i,g,int(hit)))
            if R:bad[tuple(map(int,V[j]))]=(m.tolist(),R)
        print(case,col,bad,flush=True)
if __name__=='__main__':
    import sys
    for a in map(int,sys.argv[1:]):inspect(a)
