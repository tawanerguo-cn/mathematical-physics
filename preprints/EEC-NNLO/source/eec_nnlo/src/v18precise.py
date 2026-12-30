"""Guard digits check of the most ill-conditioned approach using integer numerators."""
from v18flow_check import *
from mpmath import mp
import math
@lru_cache(None)
def cache():
    P,M,E,G,A,B,H,K,cols=compile_trace()
    records=list(blocks(False))
    lcm=math.lcm(*(int(v.denominator) for *_,p in records for r,v in p.terms()))
    q=[int(v*lcm) for *_,p in records for r,v in p.terms()]
    parts=[];start=0
    for c,k,e,p in records:
        end=start+len(p)
        parts.append((c,k,int(B[start]),len(e)-2,[(int(H[j]),q[j])for j in range(start,end)]))
        start=end
    return P.tolist(),M.tolist(),E.tolist(),G.tolist(),parts,lcm
def trace_high(s,b):
    # Round masses to common fixed point, evaluate homogeneous numerator exactly.
    P,M,E,G,parts,lcm=cache()
    sc=10**53
    m=[int(mp.nint(sc*x))for x in s]
    u=[sum(x for x,y in zip(m,row)if y)for row in M];u[31]=1
    out=Counter()
    for p,e in zip(P,E):
        x=[u[j]for j in p]+[1]
        num=[x[i]*x[j]*x[k]*x[l]for i,j,k,l in G]
        den=[math.prod(u[j]for j in row)for row in e]
        for c,k,j,n,A in parts:
            out[c,k]+=mp.mpf(sum(w*num[r]for r,w in A))/den[j]
    return {c:mp.fsum(v*(-b)**k for (d,k),v in out.items() if c==d)*sc**2/(120*lcm) for c in set(c for c,k in out)}
def solve():
    mp.dps=64;b=mp.mpf('.035');h=1+b;z=mp.mpf('.01')
    sec=list(sectors())[17];n,i,orbit,V,lab=sec
    axes=[k for k,v in enumerate(lab)if v in (0,1,3,4,7)]
    logs=np.array([-.93,-.6,-.77,-.58,-.9,-1.1])
    ref=value(sec,axes,logs,'.01')
    logs[axes]-=12
    q=[mp.exp(v)for v in logs@V]
    t=[x*K/(1+K-K*x)for x,K in zip(q,[11]*3+[32768]*3)]
    r={31:1};Y=[mp.matrix(3,1)for i in range(5)];sign=[1]*5
    a,u,c=map(mp.mpf,['.32','-.37','.62']);p=mp.sqrt(1-u*u)
    vec=[mp.matrix([1,0,0]),mp.matrix([a,mp.sqrt(1-a*a),0]),mp.matrix([u,c*p,mp.sqrt(1-c*c)*p])]
    L=trees[n]
    for m,i,j in nodes(L)[::-1]:
        if m==31:
            for l in range(5):
                if j>>l&1:sign[l]=-1
            continue
        parent=min((v for v in r if v&m==m),key=int.bit_count);k=L.index(m)
        r[m]=r[parent]*t[3+k]
        for l in range(5):
            if j>>l&1:Y[l]+=mp.sqrt(r[m])*vec[k]
    d=[1+mp.fdot(y,y)for y in Y]
    W=[mp.matrix([*(2*y/v),sg*(2/v-1)])for y,v,sg in zip(Y,d,sign)]
    D=[mp.norm(W[i]-W[j])**2/4 for i,j in edges]
    part=mp.mpf(float(partition(np.array([float(v)for v in D]))[n]))
    alpha=[1,1,*t[:3]];s=[alpha[i]*alpha[j]*v for (i,j),v in zip(edges,D)]
    S=sum(s);anchors=[mp.mpf(float(smooth(float(110*v/S-10))))for v in s]
    part*=anchors[0]/sum(anchors)*10*orbit*abs(round(np.linalg.det(V)))*mp.fprod(1+x for x in t)
    J=mp.fprod(r.values())/mp.fprod(d)**2
    part*=(J*mp.fprod(alpha)**2/S**5)**h*S**2
    part/=mp.exp(b*sum(float(v)*load_rate[j] for v,j in zip(logs,lab)))
    X=[sum(y for p,y in zip(edges,s)if i in p)for i in range(5)]
    C=mp.ones(5,5)
    for (i,j),y in zip(edges,s):C[i,j]=C[j,i]=1-2*y*S/(X[i]*X[j])
    y=Counter();count=0
    for i,j in edges:
        v=(1-C[i,j])/2;u=(v-mp.mpf('.04'))/mp.mpf('.92')
        if not 0<u<1:continue
        e=mp.exp(-1/u+1/(1-u));psi=e/(1+e)**2*(1/u**2+1/(1-u)**2)/mp.mpf('.92')
        if psi<mp.mpf('1e-40'):continue
        f=mp.sqrt(z*(1-v)/(v*(1-z)))
        R=C.copy()
        for l,g in [(1,(1/f-1)/(4*(1-v))),(-1,(f-1)/(4*v))]:
            Y=C[:,i]+l*C[:,j];R+=g*Y*Y.T
        a=[mp.sqrt(R[k,k])for k in range(5)]
        N=mp.fdot(X,a)/(2*S)
        A=[X[k]*X[l]*(a[k]*a[l]-R[k,l])/(2*S*N**2) for k,l in edges]
        jac=N**(-7-8*b)/mp.fprod(a[k]for k in range(5)if k not in (i,j))
        wt=psi*v*(1-v)*jac*X[i]*X[j]*a[i]*a[j]/(2*S**2*N**2*z*(1-z))
        for col,val in trace_high(A,b).items():y[col]+=val*part*wt
        count+=1
        print(count,i,j,flush=True)
    err=max(abs(y[c]-mp.mpf(str(ref[c])))for c in y)/max(map(abs,ref.values()))
    print('high',err,flush=True)
    (root/'results/v18precise.json').write_text(json.dumps(dict(sector=17,z='.01',log_shift=-12,relative=float(err),values=y),default=str,indent=1)+'\n')
if __name__=='__main__':solve()
