"""Residual m=7 periods after the maximal beta subchain. Only d=2 and d=3 occur."""
from v20rfseven_guard import install,usage
if __name__=='__main__':install(900)
from v20backm67int import *
from v20backm67beta import chain
def residual(P,t):
    A={}
    def ok(d,entries):
        if d!=t:return False
        R=entries[0][0].context();x,y,*more=R.gens()
        z=more[0]if more else 0
        support=([x,y,x+y,1+x+y,1+y]if t==2 else
                 [x,y,z,x+y,1+x+y,x*z**2+y,x*z**2+y+1])
        E={str(p):a for p,a in entries}
        if set(E)!=set(map(str,support)):return False
        m=[E[str(f)]for f in support]
        if t==3:
            m[2]=tuple(Q(a,2)for a in m[2])
            m[0]=tuple(u-v for u,v in zip(m[0],m[2]))
        A['map']=m
        return True
    v=chain(P,ok)
    if not v or not A:return
    w,L,C=v
    width=w*(2 if t==3 else 1)
    X,sign=matrix(width,L)
    W=np.array([[int(v*width)for v in h]for h in A['map']])
    assert all(u==v*width for a,b in zip(W.tolist(),A['map'])for u,v in zip(a,b))
    return width,X,sign,W,C
def compile_plans():
    A=[];baseplans=plans()
    z=Counter()
    for i,j,m,l,e,M,r in records():
        if (i,j)in baseplans:continue
        p=initial(base('RV',e,M),r)
        for t in (2,3):
            q=residual(p,t)
            if q:break
        if not q:raise AssertionError((i,j))
        w,X,s,Y,C=q
        gam=gammas(X,w,len(r)-1);rates=gammas(Y,w,len(r)-1)
        z[t,w,tuple(map(str,rates))]+=1
        print(i,j,t,w,'gam',list(map(str,gam)),'res',list(map(str,rates)),flush=True)
        A.append([i,j,m,l,t,w,X.tolist(),s,Y.tolist(),C])
    print(z,flush=True)
    save('_exc',dict(rows=A))
if __name__=='__main__':compile_plans()
