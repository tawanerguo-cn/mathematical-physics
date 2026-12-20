"""b^-3 angular check of all lower families. Resolve negative exponents by cube IBP."""
from v20jric_audit4_other import *
from itertools import combinations
def omit(t,i):return t[:i]+t[i+1:]
def change(t,i,k):return t[:i]+(k,)+t[i+1:]
def remove_variable(L,i):
    R=[]
    for p,m,h in L:
        b=defaultdict(Q)
        for a,c in p:b[omit(a,i)]+=c
        R.append((tuple(sorted(b.items())),m,h))
    return tuple(R)
def polydata(P,M,V,q,wl):
    L=[]
    for i,(g,m)in enumerate(zip(P,wl)):
        h={0:-8,5:1,6:-2}.get(i,0)
        if not m and not h:continue
        b=defaultdict(Q)
        for e,c in g.terms():
            a=tuple(map(int,V[q]@np.array(e[:-1],dtype='int64')-M[q,i]))
            b[a]+=c
        p=tuple(sorted(b.items()))
        assert p[0][0]==(0,)*len(q)and p[0][1]==1
        if len(p)>1:L.append((p,int(m),h))
    return tuple(L)
def lift(L,a,S,b,v,d):
    n=sum(t<=0 for t in a)+1-b
    if n<3 or (not v and (not d or n==3)):return
    if min(a,default=0)>=0:
        assert n<=4,(n,a,S,b,L)
        yield L,a,S,b,v,d
        return
    i=a.index(-1)
    # int_0^1 x^(-2+b*S_i) F = (int_0^1 x^(-1+b*S_i) F' - F(1))/(1-b*S_i)
    d+=v*S[i]
    if n>=4:
        yield from lift(remove_variable(L,i),omit(a,i),omit(S,i),b,-v,-d)
    for j,(p,m,h)in enumerate(L):
        if not m and (not h or n==3):continue
        for e,c in p:
            if not e[i]:continue
            x=tuple(r+s for r,s in zip(a,e))
            if sum(g<=0 for g in x)<b+2:continue
            z=e[i]*c
            yield from lift(change(L,j,(p,m-1,h)),x,S,b,v*m*z,(d*m+v*h)*z)
def face(L,f):
    den=[];logs=[]
    for p,m,h in L:
        g=tuple((tuple(t for i,t in enumerate(a)if i not in f),c)for a,c in p if all(a[i]==0 for i in f))
        if len(g)==1 and g[0][1]==1:continue
        if m:den.append((g,m))
        if h:logs.append((g,h))
    return tuple(sorted(den)),logs
def evalrecords(N,T):
    dst=defaultdict(Q);top=defaultdict(Q);stat=Counter()
    for flag,b,D,terms,k,P,V,M,wl,lo,q,n,sel,L,S in both(N,T):
        size=8*abs(int(fmpz_mat(V[q].tolist()).det()))
        data=polydata(P,M,V,q,wl)
        s0=tuple(map(int,S[q]))
        for j in sel:
            v0=D[j][1]*size
            for pol,a,sl,g,v,d in lift(data,tuple(map(int,L[j,q])),s0,b,v0,Q(0)):
                act=[i for i,h in enumerate(a)if h==0]
                assert all(sl[i]for i in act)
                stat[flag,len(act)+1-g]+=1
                for count in range(g+2,len(act)+1):
                    for f in combinations(act,count):
                        div=prod(sl[i]for i in f)
                        den,logs=face(pol,f)
                        other=[i for i in range(len(a))if i not in f]
                        h=tuple(a[i]for i in other)
                        c=v/div
                        if count==g+2:
                            if c:dst[den,h,0]+=c
                        else:
                            assert count==g+3 and all(h)
                            dst[den,h,0]+=(d-v)/div
                            if not c:continue
                            top[den,h,0]+=c
                            for i,t in enumerate(other):dst[den,h,i+1]+=c*sl[t]
                            for key,w in logs:dst[den,h,key]+=c*w
    return {k:x for k,x in dst.items()if x},{k:x for k,x in top.items()if x},stat
def runone(N,T,c):
    code=''.join(map(str,N));t0=time.time()
    d,w,stat=evalrecords(N,T)
    fp=s.Rational(fetch('v20jric_audit4_fp')[c]['by_N'][code][3])
    reference=16*s.Rational(fetch('v20jric_audit4_'+c)['by_N'].get(code,0))
    r4=quadrature(w,18)
    assert abs(r4-float(reference))<1e-9,(c,N,r4,reference)
    r3=[quadrature(d,z)+float(fp)for z in (15,23)]
    print(c,code,len(d),len(w),r4,r3,round(time.time()-t0,2),flush=True)
    return dict(terms3=len(d),terms4=len(w),fp=str(fp),four=r4,three=r3)
def runall(c,resume=False):
    dest=results/f'v20jric_audit4_other_{c}.json'
    W=rows(c)
    done=json.loads(dest.read_text(encoding='utf8'))['by_N']if resume and dest.exists()else {}
    data=dict(by_N=done,comparisons={})
    for name in ('v20jrplain','v20jrrot','v20jreik','v20rvjet_box'):
        ref=fetch(name);block=sorted({tuple(n)for col,e,n in ref['families']if col==c})
        for N in block:
            code=''.join(map(str,N))
            if code in done:continue
            done[code]=runone(N,W[N],c)
            dest.write_text(json.dumps(data,indent=1)+'\n',encoding='utf8')
        target=16*s.sympify(ref['A3_RV_b'][c]['-3'])
        values=[fsum(done[''.join(map(str,N))]['three'][i] for N in block)for i in (0,1)]
        diff=[x-float(target)for x in values]
        data['comparisons'][name]=dict(K3_exact=str(target),values=values,diff=diff)
        print(c,name,target,diff,flush=True)
        dest.write_text(json.dumps(data,indent=1)+'\n',encoding='utf8')
if __name__=='__main__':
    for c in sys.argv[1:]:
        if c!='--resume':runall(c,'--resume' in sys.argv[1:])
