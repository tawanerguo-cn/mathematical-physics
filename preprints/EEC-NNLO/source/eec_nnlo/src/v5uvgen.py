from v4b_tree import *
from v4b_codegen import regular
from math import comb
from itertools import permutations
from collections import Counter
a,b,c,d,e,f=C.gens()
def denpoly(tag):
 M={m:sum(s for s,k in zip(C.gens(),pairs) if all(m>>j&1 for j in k)) for m in range(16)}
 den={m:max(dn.count(m) for i,dn,n,P in rows() if i==tag) for m in M}
 poly=[C.constant(0) for _ in range(4)]
 for i,dn,n,P in rows():
    if tag!=i:continue
    z=P*prod(M[k]**(v-dn.count(k)) for k,v in den.items())
    for j in range(n+1):poly[j]+=comb(n,j)*4**(n-j)*(-2)**j*z
 if tag==3:
    for j,c0 in enumerate((-2,2)):
        poly[j]-=c0*(b*e-c*d)**2*sum(C.gens())
    for j,q in enumerate(poly):
        poly[j],rem=divmod(q,f)
        assert not rem
 return poly
def polys():
 return [*regular(),denpoly(3),denpoly(4)]
def choices(tag):
 for l in permutations(range(4)):
    if tag!=3 and (l[0]>l[1] or l[2]>l[3]):continue
    inds=[pairs.index(tuple(sorted((l[i],l[j])))) for i,j in pairs]
    yield l,inds
def calc():
 for tag,pol in enumerate(polys()):
    print(tag,[len(p) for p in pol])
    for outer in (0,1):
        freq=Counter()
        for l,inds in choices(tag):
            W=[0,2,0,2,0,2];Y=[0,4*(1-outer),0,0,0,2*outer]
            DX,DY=[W[k] for k in inds],[Y[k]for k in inds]
            den=[[0,1,1,1,1,0],[0,1,1,1,1,1],[0,0,0,0,0,1],[0,0,0,1,0,1]][tag]
            def dot(h,x):return sum(i*j for i,j in zip(h,x))
            rx=dot(den,DX)-4;ry=dot(den,DY)-4+2*outer
            freq[rx,ry]+=1
            for q in pol:
                for h,v in q.terms():
                    assert dot(h,DX)>=rx and dot(h,DY)>=ry,(tag,l,h,rx,ry)
        print(outer,freq)

def generator():
    from v4b_codegen import invariant
    out=(ROOT/'build/v5uv.hpp');out.parent.mkdir(exist_ok=True)
    ff,fa,fd,fe=polys()
    for q in fe:assert q==q.compose(c,b,a,f,e,d)
    code=[]
    def func(name,pol,alphabet,den):
        cache={}
        def reg(val):
            if val not in cache:
                key='y'+str(len(cache))
                cache[val]=key
                code.append('const real '+key+'='+val+';')
            return cache[val]
        def horner(tab):
            if not tab:return '0'
            if len(tab)==1 and sum(next(iter(tab)))==0:return str(next(iter(tab.values())))
            i=max(range(len(alphabet)),key=lambda j:sum(h[j]>0 for h in tab))
            lo={};hi={}
            for h,c0 in tab.items():
                if h[i]:
                    r=list(h);r[i]-=1;hi[tuple(r)]=c0
                else:lo[h]=c0
            t=horner(hi);v=alphabet[i]
            if t!='1':v=reg(v+'*('+t+')')
            if lo:v=reg(v+'+('+horner(lo)+')')
            return v
        code.append('static inline void '+name+'(const real *s,real *o){')
        code.append('const real a=s[0],b=s[1],c=s[2],d=s[3],e=s[4],f=s[5];')
        if len(alphabet)==7:code.append('const real U=b+c,V=d+e,P=b*c,L=d*e,X=b*e+c*d;')
        for j,q in enumerate(pol):
            assert all((den*v).q==1 for h,v in q.terms())
            code.append(f'o[{j}]='+horner({tuple(map(int,h)):int(v*den) for h,v in q.terms()})+'/'+str(den)+'.0L;')
        code.append('}')
    func('gluon',[invariant(q) for q in ff+fa],'aUVPLXf',4)
    func('direct',fd,'abcdef',1)
    func('exchq',fe,'abcdef',1)
    # Leading part of P_A when a single gluon is the soft leg.
    for k in range(4):
        subset=[i for i,u in enumerate(pairs) if k in u]
        if 0 in subset:continue
        assert all(sum(h[i] for i in subset)>=1 for q in fa for h,v in q.terms())
        func('col'+str(k),[C.from_dict({h:v for h,v in q.terms() if sum(h[i] for i in subset)==1}) for q in fa],'abcdef',4)
    for name,tag in [('G',0),('E',3)]:
        idx=[inds for p,inds in choices(tag) if tag==0 or p[1]<p[3]]
        code.append('constexpr int '+name+'[][6] = {'+','.join('{'+','.join(map(str,q))+'}' for q in idx)+'};')
    # Check the regular terms under all permutations and normal crossings.
    calc()
    out.write_text('\n'.join(code)+'\n')
if __name__=='__main__':generator()
