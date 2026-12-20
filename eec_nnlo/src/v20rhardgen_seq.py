"""Linear-cost high-order generator from the post-integration recurrence polynomials."""
from v20rfseven_guard import install
if __name__=='__main__':install(920)
from v20rhardgen625 import *
source8=results/'v20rhardgen8.json'
def decode(p):
    return S.from_dict({(i,j):Q(v)for i,j,v in p})
def lookup(i,c):
    for row in json.loads(source8.read_text(encoding='utf8'))['tables']:
        if i==row['i'] and c==row['col']:return row
    raise KeyError((i,c))
def stream(i,c,through,top=0):
    """Yield the full Laurent coefficient of x^p Q from p=-k to through, inclusive."""
    row=lookup(i,c);k=row['shift'];s=row['s']
    P=decode(row['num']);D=decode(row['den'])
    init={int(n):(decode(u),decode(v)) for n,(u,v)in row['init'].items()}
    # All uncancelled Laurent poles lie within order six, by v20rhardall.
    cap=max(9,top+9);ctx.cap=max(ctx.cap,cap)
    F=Series([1],prec=cap)
    for n in range(through+k+1):
        A,B=init.get(n,(P,D));u=eval_at(A,n);v=eval_at(B,n)
        if not v:raise ArithmeticError((i,c,n,'zero denominator'))
        if u:
            val=lambda q:next(j for j,h in enumerate(q.coeffs())if h)
            assert val(v)-val(u)<=6
        yield n-k,series(u*Poly(F.coeffs()),v,top)
        F*=-Series([1+n,2],prec=cap)/Series([1+n,3+s],prec=cap)
        if n:F*=Series([n,-3],prec=cap)/Series([n,-s],prec=cap)
        else:F*=Q(3,s)
if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser()
    p.add_argument('group',type=int);p.add_argument('color',type=int)
    p.add_argument('power',type=int);p.add_argument('--top',type=int,default=0)
    a=p.parse_args()
    for j,q in stream(a.group,a.color,a.power,a.top):print(j,q,flush=True)
