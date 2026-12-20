"""Two fixed gaps, one unrestricted gap. The loop scale omits the free gap."""
if __name__=='__main__':
    import v20rfseven_guard as guard
    guard.install(880)
    assert guard.keep
from v20backm2_plan import *
import v20hard
rv=v20hard._private('v20backrad_rvtop')


@cache
def free_raw(u,H,U,sl):
    assert sl==3 and u<3
    n=len(H)
    R=diff(r,x(2))if u==2 else r
    raw=Counter();base=Counter()
    active=tuple(int(k!=u)for k in range(3))
    for i,j,f,d in chord(H):
        nu=plus(eps(n,i),eps(n,j))
        t=diff(plus(U[i],U[j],d),active)
        assert min(t)>=0
        lead,sub=source(u,f)
        for g0,h,v in ((Z3,z,1),*sub):
            d=plus(g0,t)
            a=plus(lead,h,scaled(R,d[u]))
            d=tuple(0 if l==u else k for l,k in enumerate(d))
            if any(d):raw[d,a,nu]+=v
            else:base[i,j,a]+=v
    assert all(q==1 for q in base.values())
    return tuple(base),tuple((d,a,t,w)for (d,a,t),w in raw.items()if w)


rv.raw_loop=free_raw


def records(u,start=0,stop=1016):
    data=[tuple(plans(e,tuple(M)))for e,M,R in getlines('RV')]
    with gzip.open(path(0,1016),'rt',encoding='utf8')as fp:
        for line in fp:
            if not start<=int(line[1:line.index(',')])<stop:continue
            i,j,col,Y=json.loads(line)
            args=data[i][j]
            if args[3]==u:yield i,col,args,Y


def profile():
    for u in range(3):
        D=Counter();count=Counter();sets=set()
        for i,col,args,Y in records(u):
            a0,ext,H,u,U,S,B,D0=args
            lab=labels(u,B)
            assert lab==free_raw(u,H,U,3)[0]
            key=(len(H),S,tuple((i,j,name(t))for i,j,t in lab))
            count[key]+=len(Y)
            for d,lap,e,nu,nb,q in Y:
                D[tuple(d[:u]+d[u+1:])]+=1
                sets.add((key,tuple(d),lap,tuple(e),tuple(nu)))
        print('gap',u,len(sets),len(count),sum(count.values()),sorted(D.items()))
        for key,n in sorted(count.items()):print(key,n)


def write(u,start=0,stop=1016):
    t0=time.monotonic()
    D=defaultdict(pp);head={};seen=0
    r0=diff(r,x(2)) if u==2 else r
    prev=-40
    for i,col,args,Y in records(u,start,stop):
        a0,ext,H,u,U,S,B,D0=args
        lab=free_raw(u,H,U,3)[0]
        row=(len(H),S,lab)
        id0=head.setdefault(row,len(head))
        if i>=prev+100:
            print('gap',u,i,len(D),seen,round(time.monotonic()-t0),flush=True);prev=i
        for d,lap,e,nu,nb,q in Y:
            seen+=1
            L=len(H)-2-lap
            w=P([0]*nb+[Q(q)])
            for k in range(1,2+int(min(d[:u]+d[u+1:])>=1)):
                rem=tuple(t+1-k if h!=u else 0 for h,t in enumerate(d))
                h0=scaled(r0,k-1-d[u])
                for gap,raw in rv.outkernel(u,ext,tuple(e),-2,k,rem).items():
                    for y,t,l,n in rv.inker(u,H,U,3,L,sum(nu),gap):
                        co=jet(w*n)
                        if not co:continue
                        v=plus(nu,t)
                        for h,q0 in raw:
                            hh=plus(h0,h,y)
                            D[id0,col,k,v,l,hh]+=jet(co*q0)
    n=0
    name=f'v20backm2_gap{u}'+(f'_{start}_{stop}'if start or stop!=1016 else '')
    dest=results/(name+'.gz')
    with gzip.open(dest.with_suffix('.part'),'wt',encoding='utf8',compresslevel=3) as out:
        out.write('{"head":'+json.dumps(list(head),separators=(',',':'))+',"rows":[')
        for (a,col,k,v,l,hh),q in D.items():
            if not q:continue
            if n:out.write(',')
            out.write(json.dumps([a,col,k,v,l,hh,list(map(str,q.coeffs()))],separators=(',',':')))
            n+=1
        out.write(']}')
    dest.with_suffix('.part').replace(dest)
    print('done',u,len(head),seen,len(D),n,round(time.monotonic()-t0),flush=True)


if __name__=='__main__':
    import sys
    if not sys.argv[1:]:profile()
    for arg in sys.argv[1:]:write(*map(int,arg.split(',')))
