"""Check all logarithmic corners directly at the two-variable integrand level."""
if __name__=='__main__':
    import v20rfseven_guard as guard
    guard.install(930)
    assert guard.keep
from v20h3fp import *


def zero_suffix(word):
    for j in range(len(word)+1):
        yield word[:len(word)-j],j
        if j==len(word) or word[-j-1]!=0:return


@lru_cache(None)
def scalar(u,quark):
    # Leading log polynomial in t at v=t or v=1-t.
    tab={u:s.S.One} if quark else m.reflected(u)
    return {len(w):a/s.factorial(len(w))for w,a in tab.items() if not any(w) and a}


def plus(dst,key,a,b):
    for t in s.Add.make_args(s.expand(a)):
        if not t:continue
        q,x=t.as_coeff_Mul()
        dst[key,x]+=K(q)*b


def corner(swap,i,c,p,quark,tab):
    # r=t*x, v=1-t (soft) or v=t (quark). In the first case
    # the moving pole v-1 scales to -1, in the second v scales to 1.
    a=2 if quark else 3
    for w,poly in m.expansion(swap,i):
        if not set(w)<={0,a}:continue
        for u,coef in poly.items():
            for j,b in scalar(u,quark).items():
                for word,k in zero_suffix(w):
                    plus(tab,(j+k,word),coef*c*b/s.factorial(k),p)


def upper(swap,i,c,p,tab):
    # Coefficient of log(W)^k at r=v. Only the string of first v's contributes.
    for w,poly in m.expansion(swap,i):
        for k in range(len(w)+1):
            for u,coef in m.times(m.endpoint(w[k:]),poly).items():
                plus(tab,(u,k),coef*c/s.factorial(k),p)
            if k==len(w)or w[k]!=2:break


def clean(tab):
    return {k:t for k,t in tab.items()if t}


def omitted_letter(color):
    """The projected dlog(1+Z) vanishes even after removing the antenna R."""
    rows=defaultdict(lambda:defaultdict(Fraction))
    links=defaultdict(list)
    for k,i,j,c in m.MAT:links[i].append((k,j,c))
    for e,hg,q,p,z in source(color):rows[e,p,z][m.IDX[hg]]+=q
    def normalized(r):return tuple(sorted((i,b)for i,b in r.items()if b))
    table={normalized(r)for r in rows.values()}
    counts=[]
    for _ in range(4):
        counts.append(len(table))
        new=set()
        for row in table:
            vals=defaultdict(lambda:defaultdict(Fraction))
            for i,b in row:
                for k,j,c in links[i]:vals[k][j]+=b*c
            assert not normalized(vals[6]),(color,row)
            for k,d in vals.items():
                if t:=normalized(d):new.add(t)
        table=new
    return counts


def check(c):
    start=time.perf_counter()
    m.ST,m.IDX,m.MAT=g.reduction(c)
    for f in (m.bottom,m.expansion,m.top,m.bottom1):f.cache_clear()
    hot=[out(),out()]
    W=out()
    stats=[0]*3
    for swap in [0,1]:
        order=(1,0,2,4,3,5) if swap else tuple(range(6))
        for exp,hg,q,p,z in source(c):
            i=m.IDX[hg]
            coeff=-s.Rational(q)*s.pi**(2*p)*Z3**z/8
            a,b,h,d,e,k=[exp[j]for j in order]
            assert h>=-1 and a+b+k>=-2 and a+h+e>=-2
            if h==-1:
                stats[2]+=1
                upper(swap,i,coeff,v**(a+e)*(1-v)**(b+d),W)
            if a+b+k==-2:
                stats[0]+=1
                corner(swap,i,coeff,v**(1+a)*(1+v)**k,False,hot[0])
            if a+h+e==-2:
                stats[1]+=1
                corner(swap,i,coeff,v**a*(1-v)**h,True,hot[1])
    assert not clean(W),(c,'qqbar edge',list(clean(W).items())[:10])
    assert not clean(hot[1]),(c,'quark corner',list(clean(hot[1]).items())[:10])
    Y,Z=s.symbols('LY LZ')
    poly=0
    for ((j,w),x),b in clean(hot[0]).items():
        assert not any(w) and not b.as_expr().free_symbols,(c,j,w,x,b)
        poly+=b.as_expr()*x*Z**j*(Y-Z)**len(w)/s.factorial(len(w))
    poly=s.expand(poly)
    assert s.expand(poly-poly.xreplace({Y:Z,Z:Y}))==0
    print(c,stats,round(time.perf_counter()-start,2),poly,flush=True)
    return dict(candidate_rows=stats,soft_gluon_polynomial=str(poly),soft_quark_leading=0,qqbar_residue=0,
                omitted_letter_row_counts=omitted_letter(c))


def main():
    data={c:check(c)for c in COLORS[:-1]}
    save(RESULTS/'v20h3fp_corners.json',dict(
         convention='F(Y,Z) ~ P(log Y,log Z)/(Y Z) for Y,Z to zero at fixed positive ratio.',
         row_counts=['soft_gluon','soft_quark','qqbar_edge'],checks=data))


if __name__=='__main__':main()
