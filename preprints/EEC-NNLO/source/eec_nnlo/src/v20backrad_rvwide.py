"""Wide b-degree version of the one-gap rapidity compression."""
from v20rfseven_guard import install
if __name__=='__main__':install(870)
from v20backrad_rvone import *
from v20backrad_rvmore import allrows
def jet(x):return x.truncate(5)
def basis(u,k,raw):
    T=defaultdict(pp)
    for (col,h,sh,l),q in raw.items():
        if not q:continue
        x,y,z,g,t,j,r,p,a,c=h
        assert z==t==j==0
        assert x+y+g+a+c==-k or u==2 or u==0
        for (xx,yy),w in polyXY(g,0,0).items():
            if u==2 and x+xx<0 and y+yy>=0:
                T[col,sh,l,'D',x+xx,y+yy,r,p]+=q*w;continue
            for tag,n in reduce(x+xx,y+yy,r,p,a,c).items():T[(col,sh,l,*tag)]+=q*w*n
    return {k:jet(q)for k,q in T.items()if jet(q)}

def compress(only=None,mirror=False):
    plans=[tuple(freeplans(e,tuple(M)))for e,M,R in getlines('RV')]
    out=defaultdict(lambda:defaultdict(pp))
    cnt=Counter();tm=time.monotonic();prev=-200
    for i,j,col,Y in allrows(0):
        a0,ext,H,u,F,D=plans[i][j]
        if mirror:
            def rev(m):return sum(1<<(3-i)for i in range(4)if (m>>i)&1)
            ext,H,u=tuple(sorted(map(rev,ext))),tuple(map(rev,H)),2-u
            perm=tuple(E.index((3-j,3-i))for i,j in E)
            Y=[(d[::-1],lap,tuple(e[j]for j in perm),nu,nb,q)for d,lap,e,nu,nb,q in Y]
        if only is not None and u!=only:continue
        U=(Z3,)*len(H)
        base,_=raw_loop(u,H,U,2)
        if i>prev+100:
            print(i,round(time.monotonic()-tm),cnt,[len(o)for o in out.values()],flush=True);prev=i
        for d,lap,e,nu,nb,q in Y:
            L=len(H)-2-lap
            w=P([0]*nb+[Q(q)])
            for k in range(1,2+int(min(d[:u]+d[u+1:])>=1)):
                rem=tuple(t+1-k if j0!=u else 0 for j0,t in enumerate(d))
                rr=diff(r,x(2))if u==2 else r
                offset=scaled(rr,k-1-d[u])
                rem0=outkernel(u,ext,tuple(e),-3,k,rem)
                for gap,raw in rem0.items():
                    for y,t,l,n in inker(u,H,U,2,L,sum(nu),gap):
                        sh,sc=shape0(base,plus(nu,t))
                        co=jet(w*n*sc)
                        if not co:continue
                        for h,q0 in raw:
                            out[u,k][col,plus(h,y,offset),sh,l]+=jet(co*q0)
                            cnt[u,k]+=1
    mark="m" if mirror else ""
    for (u,k),T in out.items():
        raw=basis(u,k,T)
        rec=[[key,list(map(str,q.coeffs()))]for key,q in raw.items()]
        (results/f'v20backrad_rvwide{mark}_{u}_{k}.json').write_text(json.dumps(rec,separators=(',',':'))+'\n',encoding='utf8')
        print('raw',u,k,len(T),len(raw),flush=True)
shape0=lru_cache(50000)(shape)
def readwide(u,k,mark=""):
    for key,val in json.loads((results/f'v20backrad_rvwide{mark}_{u}_{k}.json').read_text()):
        col,(l,h,t,A,B),L,*tag=key
        yield col,(l,h,t,tuple(A),tuple(B)),L,tag,P(list(map(Q,val)))

if __name__=='__main__':
    import sys
    compress(mirror='--mirror' in sys.argv)
