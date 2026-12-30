"""Independent lower-pole direct sector checks for all FFF topologies."""
from v20jric_audit4_sum import *
from flint import fmpz_mat
def catalog(N,T):
    for order in perm:
        lo,wl,out=combine(T,N,order)
        P,B,V,M,cones,slope=chart(N,order)
        near=tuple(sorted((order[0],order[2])))
        w0=V@lo[:-1]+M@wl
        for b,G in out.items():
            D=list(G.terms())
            terms=np.array([list(map(int,e))for e,v in D]);t=terms[:,-1]
            vals=terms[:,:-1]@V.T+w0+(t[:,None]+1)//2*V[:,2][None,:]
            for k,(i,j)in enumerate(pairs):
                L=vals+(B[i]+B[j])@V.T
                S=slope-3*int((i,j)==near)*V[:,2]
                for q in cones:
                    n=(L[:,q]<=0).sum(1)+1-b
                    sel=np.flatnonzero(n>=3)
                    if len(sel):yield order,b,D,terms,k,P,V,M,wl,lo,q,n,sel,L,S
def scan():
    for N,T in rows().items():
        stat=Counter()
        for order,b,D,terms,k,P,V,M,wl,lo,q,n,sel,L,S in catalog(N,T):
            for z in sel:
                f=q[L[z,q]<=0]
                stat[int(n[z]),b,int(min(L[z,f])),int(np.any(S[f]==0)),int(np.any(V[f,2]))]+=1
        print(N,stat,flush=True)
if __name__=='__main__':scan()

