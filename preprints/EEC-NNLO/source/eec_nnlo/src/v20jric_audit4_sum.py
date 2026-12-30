"""Common numerator before extracting any near-collinear face."""
from v20jric_audit4_rad import *
from flint import fmpq_poly as Poly
from math import prod
def combine(T,N,order,preferred=(0,1,2),fixed=False):
    X,U,W,d=powers(T);P,B,V,M,y,slope=chart(N,order)
    ix=2-order[0] # index complement to local x
    assert all(a[4]>=-1 for a,g,p in T)
    R=np.column_stack([X@B+U,X[:,3+ix]])
    lo=R.min(0);wl=W.min(0)
    pol=defaultdict(lambda:defaultdict(lambda:defaultdict(Q)))
    for k,((u,_,v,_,A,l,e),g,p)in enumerate(T):
        num=p(Poly([4,2]))*(Poly([0,1])*prod(Poly([j,-1])for j in range(1,A)) if A>0 else -1 if not A else Poly([1,-1,1,-1,1,-1,1]))
        key=tuple(map(int,W[k]-wl))
        exp=tuple(map(int,R[k]-lo))
        for b in preferred:
            if num[b]:pol[b][key][exp]+=num[b]
    C=P[0].context();z=C.gens()[-1]
    out={}
    for b,Z in pol.items():
        q=C.constant(0)
        for h,k0 in Z.items():
            poly=C.from_dict(dict(k0))
            for m,t in zip(P,h):
                if t:poly*=m**t
            q+=poly
        if q:out[b]=q if fixed else q.compose(*C.gens()[:-1],z+1)
    return lo,wl,out

def analyse(N,T,order):
    lo,wl,out=combine(T,N,order)
    P,B,V,M,y,slope=chart(N,order)
    w0=V@lo[:-1]+M@wl
    st=Counter();examples={}
    for b,G in out.items():
        D=list(G.terms())
        terms=np.array([list(map(int,e))for e,v in D]);t=terms[:,-1]
        vals=terms[:,:-1]@V.T+w0+(t[:,None]+1)//2*V[:,2][None,:]
        for k,(i,j) in enumerate(pairs):
            L=vals+(B[i]+B[j])@V.T;J=L<=0
            for q in y:
                n=J[:,q].sum(1)+1-b
                for u in np.flatnonzero(n>=4):
                    f=q[L[u,q]<=0]
                    key=(int(n[u]),int(b),int(L[u,f].min()),int(V[f,2].sum()),bool(any(V[g,2]and L[u,g]<0 for g in f)))
                    st[key]+=1;examples.setdefault(key,(k,V[f].tolist(),L[u,f].tolist(),D[u]))
    print(N,order,[(b,len(g))for b,g in out.items()],st,flush=True)
    return st,examples
def main():
    D=rows(sys.argv[1]if len(sys.argv)>1 else 'FFF');st=Counter();w={}
    for N,T in D.items():
        for order in perm:
            x,g=analyse(N,T,order)
            st.update(x);w.update(g)
    print('all',st)
    for k,v in w.items():
        if k[0]>4 or not k[3] or k[4]:print(k,v)
if __name__=='__main__':main()
