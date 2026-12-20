"""Taylor expansion at each pole before the sparse Euler recurrence."""
from v20rvjet_fastpush import *
def prodfrac(*items):
    a=()
    v=pool.constant(1)
    for p,w in items:
        a=monadd(a,p)
        v*=w
    return a,v
class Taylor(FastEuler):
    def partial_groups(self,T):
        E=self.E
        s0=time.time()
        blocks=defaultdict(dict)
        lo=defaultdict(lambda:defaultdict(int))
        for (p,k),v in T.items():
            for i,g in p:
                if len(P[i])==1 and not degrees[i][E.var]:
                    lo[k][i]=min(lo[k][i],g)
        common={k:tuple(sorted((i,v)for i,v in row.items()if v))for k,row in lo.items()}
        for (p,k),v in T.items():
            if not v.length():continue
            m=0
            ex=[0]*len(names)
            D=[];ext=[]
            for i,g in monadd(p,monscale(common.get(k,()),-1)):
                if i==E.ids[0] and g>0:m=g
                elif degrees[i][E.var]:
                    if i not in E.ids:raise ValueError(('extra polynomial',P[i]))
                    assert g<0
                    D.append((E.ids.index(i),-g))
                elif g>0 and len(P[i])==1:
                    for q,t in enumerate(degrees[i]):ex[q]+=t*g
                else:ext.append((i,g))
            b0=blocks[k,tuple(D),monadd(tuple(ext),common.get(k,())),m];e=tuple(ex)
            for j,c0 in enumerate(v.coeffs()):
                if c0:b0[e+(j,)]=c0
        groups=defaultdict(dict)
        for (k,D,ext,m),b0 in blocks.items():groups[k,D,ext][m]=pool.from_dict(b0)
        work=defaultdict(lambda:defaultdict(list))
        for (k,D,ext),N in groups.items():
            top=max(N)
            p0=ext;c0=Q(1)
            for j,d in D:
                f,g=E.coef[j][2:]
                p0=monadd(p0,monscale(g,-d));c0*=f**(-d)
            for i,d in list(D)+[(-1,top-sum(g for j,g in D)+1)]:
                if d<=0:continue
                c=c0;p=p0;L=[]
                for j,r in D:
                    if i==j or (i<0 and j==0):continue
                    f,g=E.diff(max(i,0),j)
                    if i<0:L.append((r,g,f))
                    else:
                        p=monadd(p,monscale(g,-r));c*=f**(-r)
                        L.append((r,monscale(g,-1),1/f))
                vals=[((),pool.constant(1))]
                for l in range(1,d):
                    line=[]
                    for m in range(1,l+1):
                        a,v=vals[l-m]
                        for r,g,f in L:
                            line.append((monadd(a,monscale(g,m)),v*Q((-1)**m*r,l)*f**m))
                    vals.append(rational(line))
                shifted=[]
                for l in range(d):
                    if i<0:shifted.append(((),N.get(top-l,pool.constant(0))))
                    elif not i:shifted.append(((),N.get(l,pool.constant(0))))
                    else:
                        f,g=E.diff(i,0)
                        shifted.append(rational([(monscale(g,m-l),v*comb(m,l)*f**(m-l)) for m,v in N.items()if m>=l]))
                    q0=-(l-d+1) if i<0 else l-d
                    l0=(0,q0)if i<0 else (i,q0)
                    P1,V=rational([prodfrac(shifted[q],vals[l-q],(p,pool.constant(c)))for q in range(l+1)])
                    if V:work[l0][k].append((P1,V))
            print('pole input',k,len(N),round(time.time()-s0,1),flush=True)
        return work
    def run(self,T,check=True):
        start=time.time();E=self.E
        make=lambda:defaultdict(list)
        work=defaultdict(make)
        work=self.partial_groups(T)
        print('partial',sum(sum(map(len,t.values()))for t in work.values()),round(time.time()-start,2),flush=True)
        out=make();bad=make()
        def simple(i,k,p,v):
            D=E.bound if i<0 else E.Y[i]
            for q in range(D.ncols()):
                if D[k,q]:out[q].append((p,v*D[k,q]))
            if i>=0 and i!=E.pivot:
                C0=E.J[i]*E.B[i]-eye(self.n)
                for q in range(C0.ncols()):
                    if C0[k,q]:bad[i,q].append((p,v*C0[k,q]))
        while work:
            i,n=max(work,key=lambda h:abs(h[1]+1))
            W=work.pop((i,n))
            for k,L in W.items():
                p,v=rational(L)
                if not v:continue
                if n==-1:
                    simple(i,k,p,v)
                    continue
                for j,a,u in self.coeff(i,n)[k]:
                    f=(v*to_poly(u))%bcap
                    if not f:continue
                    if j==-1:
                        r,s,z,lc=E.coef[i];L0=s+r*E.endpoint
                        if L0:
                            c,m=factor(L0)
                            simple(-1,a,monadd(p,monscale(monadd(m,monscale(lc,-1)),n+1)),f*(c/z)**(n+1))
                        elif n<0:
                            for (m,slot),v0 in self.edge(i,-n-1,a).items():
                                simple(-1,slot,monadd(p,m),(f*to_poly(v0))%bcap)
                        continue
                    t=[0]*len(self.M);t[i]=n+1;t[j]=-1
                    for (h,m,r),g in self.partial(tuple(t)).items():
                        if h==i and m==n:continue
                        work[h,m][a].append((monadd(p,r),f*g))
            print('bucket',i,n,len(W),round(time.time()-start,1),flush=True)
        self.miss={k:V for k,L in bad.items()if (V:=rational(L))[1]}
        if check and self.miss:raise ValueError(('inactive rows',[(str(E.poles[i]),k)for i,k in self.miss]))
        return decode({k:rational(L)for k,L in out.items()})

