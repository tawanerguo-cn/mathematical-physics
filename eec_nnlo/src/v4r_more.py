"""Exact reduction of the s134 families into Gauss functions and one primitive."""
from v4r_project import *
def factor(p,c):
    return (Q([p+c,-p]),Q([1]))
def norm(s):
    return mul(beta(1,2,0,s-1),beta(1,1,0,s))
def accumulate(tab,poly,x,y,g=ONE):
    for (ia,ib,key),f in poly.items():
        k=ia+x,ib+y,key
        tab[k]=add(tab[k],mul(f,g))
def plain(h):
    return {(0,0,'1'):h}
@lru_cache(None)
def moment(j,r,s):
    # Normalized t^j u^r (1-t)^s/[1-t+alpha*t*(1-u)].
    out=defaultdict(lambda:ZERO)
    if j>=r:
        for g in range(j-r+1):
            cf=mul(beta(1,2,r,s+g-1),beta(1,1,0,s+g))
            out[0,0,'L'+str(s+g)]=scale(cf,comb(j-r,g)*(-1)**g)
    elif r:
        accumulate(out,moment(j-1,r-1,s),-1,0)
        accumulate(out,moment(j,r-1,s),-1,1,scale(ONE,-1))
        v=mul(beta(1,1,r-1,0),beta(2,1,j-1,s))
        accumulate(out,plain(v),-1,0,scale(ONE,-1))
    elif j==-1:
        assert s==-1
        out[0,0,'P']=norm(-1)
    else:
        assert j<-1
        k=j+1
        def mulk(h):return scale(h,F(1,k))
        accumulate(out,moment(k,0,s),0,0,mulk(factor(2,k+s-1)))
        accumulate(out,moment(k,0,s),0,1,mulk(factor(1,k)))
        accumulate(out,moment(k+1,0,s),0,1,mulk(scale(factor(3,k+s-1),-1)))
        accumulate(out,plain(beta(2,1,k-1,s)),0,0,mulk(scale(factor(2,-1),-1)))
    return dict(out)
def extra(r,s,swap,colour=1):
    tab,den=angles(r,s,swap,colour)
    out=defaultdict(lambda:ZERO)
    assert den.count(13)==1
    n=den.count(29)+1
    v=den.count(30)
    for key,factor0 in tab.items():
        ia,ic,ie,ir,im,it,iu,ic1=map(int,key)
        for (d1,d2,fun),f in moment(it,iu,ic1).items():
            # a,b = alpha and (1-alpha) parameters. W is the shift of w power wrt 4h.
            key=ie+ir,ia+im-n,1+ia+ir+d1,im+ie+d2,1+ic+ie+ir,1+ia+ir+im+ie-n,v,fun
            out[key]=add(out[key],mul(f,factor0))
    return {k:v for k,v in out.items() if v[0]}
def run():
    tab={}
    for r in [3,2]:
        for s in range(6,16):
            tab[f'{r}_{s}']=serial(extra(r,s,r==2))
    for r,s in [(0,3),(2,5)]:
        tab[f'{r}_{s}']=serial(extra(r,s,r==2))
    for s in range(6,16):
        assert tab[f'2_{s}']==tab[f'3_{6+(s-6+5)%10}']
    assert tab['0_3']==tab['2_5']
    write('v4r_more.json',dict(note='B1,A3 vs both S,T currents, plus A1 B1 and A3 B3, FAf. Pair colour, multiplicity, /128 included. Indices l,j,ai,bi,di,W,v,fun. Rational in epsilon ascending.',pairs=tab))
    for k,r in tab.items():print(k,len(r),sorted(set(t[0][-1] for t in r)))
    fams=set(tuple(t[0][2:]) for r in tab.values() for t in r if t[0][-2])
    print(len(fams),min(t[0] for t in fams),min(t[1] for t in fams),min(t[3] for t in fams))
if __name__=='__main__':run()
