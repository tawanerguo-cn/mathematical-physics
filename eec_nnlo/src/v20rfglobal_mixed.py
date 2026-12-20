"""Full-regulator Gaussian completion for non-exceptional crossed triples."""
from v20rfseven_guard import install
if __name__=='__main__':install(800)
from v20rfglobal_sum import *
def mixed(mode,edge):
    x,y,a,c,t,s,d,e=g[:8]
    if mode==2: # x,C,U,V,S,d,e
        C,U,V,S=y,a,c,t
        R=C*(1+U)
        H=[1+x,1+U,1+V,1+V+C,(1+V)*(1+S)+C,U+V+U*V,1+R+S,1+R,1+S]
        X,Y,Z=x,C*(1+x),1
        V0=(0,1,2,3,4)
    else:
        P,A,B,h=1+x,1+a,1+c,1+t
        U=1+a*h;Z=t+c*h;K=Z+B*y*t
        H=[A,B,h,P,U,Z,K,K+s*Z,1+B*y+s,1+s]
        X,Y,Z=(x,A*P*y,A)if mode==0 else (A,A*P*y,x)
        V0=(0,1,2,3,4,5)
    if edge==0:
        H.extend([X+Y,X+Y+Z])
    elif edge in (1,2):
        X0=X if edge==1 else Y
        H.extend([X+Y+X0*d,X+Y+X0*d+Z*(1+d)])
        V0+=(6,)
    else:
        X0=X if edge==3 else Y
        H.extend([1+e,X+Y+X0*d,X+Y+X0*d+Z*(1+d)*(1+e)])
        V0+=(6,7)
    return getset(H),V0
def cover():
    H=[]
    for mode in (0,1,2):
        for edge in range(5 if mode==2 else 3):
            K,V=mixed(mode,edge)
            assert all(j>0 for f in K for e,j in f)
            A=options(K,(*V,11),1,(11,))
            assert A is not None and len(V)<=7
            L=verify(K,A)
            assert {u for h in L for v in h['letters']for u in v}<={'-1','1'}
            H.append(dict(mode=mode,edge=edge,axes=A,layers=L))
    return H
if __name__=='__main__':
    H=cover()
    (results/'v20rfglobal_mixed.json').write_text(json.dumps(H,separators=(',',':'))+'\n','utf8')
    print(len(H),flush=True)
