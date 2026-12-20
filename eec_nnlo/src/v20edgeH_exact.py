"""Value of the h1 part of the overlapping I=7,13,15 edge master."""
import sympy as s
def value():
    p=s.pi;L=s.log(2)
    return (s.Rational(66125,6912)+5093*p**2/10368-s.Rational(679,96)*s.zeta(3)
            -89*p**4/2160-s.Rational(32,3)*s.polylog(4,s.S.Half)
            +s.Rational(4,9)*(p**2*L**2-L**4)+2*s.zeta(5)-p**2*s.zeta(3)/24)
def collapse(R,Z,G):
    assert all(max(w,default=0)<=2 and len(w)+Z.w[k]<=5 for w,k in R)
    return s.expand(sum(s.Rational(str(t))*Z.basis[k]*G(tuple((0,1,-1)[j]for j in w))
                        for (w,k),t in R.items()))
def derive(order=(0,4,3,2,1),show=True):
    from v20edgeH_gpl import stored,reduce,combine,mzv,pp
    from v20jetone_exact import periods
    Z=mzv(7);G=periods(5)
    parts=[]
    records=[]
    for i in [0,1]:
        D,C,A,_=stored(i,order,show)
        raw=reduce(i,order,show)
        v=collapse(raw,Z,G)
        ranks={str(pp(k)):M.rank()for k,M in D.items()}
        assert ranks['y^2 + y + 1']==0
        records.append(dict(swap=i,rank=C.nrows(),ranks=ranks,terms=len(raw),value=str(v),decimal=str(s.N(v,66))))
        parts.append(raw)
    out=combine(parts)
    H=collapse(out,Z,G)
    assert not s.expand(H-value()),H
    return dict(order=order,sectors=records,words=len(out),basis=list(map(str,Z.basis)),
                terms=[[str(v),k,list(w)]for(w,k),v in sorted(out.items())],
                value=str(H),decimal=str(s.N(H,92)))
def save(both=True):
    from v20edgeH import results
    import json
    a=derive()
    a.update(scope='Finite h1(R) part of the I=(7,13,15) edge master before the common prefactor.',
             h1='2 R - 3 (1+R) log(1+R) + 3 Li_2(-R)',
             convention='[rational coefficient, MZV basis index, outermost-first word] with 0=dz/z, 1=dz/(z-1), 2=dz/(z+1); tangential 0+,1-.')
    path=results/'v20edgeH.json'
    if both:
        b=derive((4,0,3,2,1))
        assert a['terms']==b['terms']
        for q,t in zip(a['sectors'],b['sectors']):assert not s.expand(s.sympify(q['value'])-s.sympify(t['value']))
        a.update(second_order=b['order'],second_sectors=b['sectors'],identical_words=True)
    path.write_text(json.dumps(a,indent=1)+'\n',encoding='utf8')
    print('H =',a['value'],a['decimal'],flush=True)
    return a
if __name__=='__main__':
    import sys
    if '--refresh' in sys.argv:
        from v20edgeH import stored
        for order in [(0,4,3,2,1),(4,0,3,2,1)]:
            for i in (0,1):stored(i,order,show=True,refresh=True)
    save('--single' not in sys.argv)
