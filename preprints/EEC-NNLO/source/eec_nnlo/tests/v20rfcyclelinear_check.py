"""Compare radial derivatives with chord subtraction and Wick's theorem."""
from v20rfcyclelinear import *
from v20rfseven_guard import install
from v20rfringfast import engine
from v20jfull_linear import Linear
import v20rffin as pure
import v20rfthirteen as triple
def check(i,c):
    ctx.cap=15
    old=json.loads(fname(i,c).read_text(encoding='utf8'))
    I,J,sec,table=next(chosen(i,c))
    assert sec is None
    U=sum(table.values(),[])
    S=TCycle(I,J,1)if 13 in I else Square(I,J,sec,False,1)
    if type(S)==Square:
        for k,L in table.items():
            B=Linear(I,J,sec,False,k)
            a=[v for v in L if sum(v[2])<=-1]
            y=(Expr(B.expression(a))*B.S**(-k)).D
            assert chain(B,a)=={p:Poly(f.coeffs())for p,f in y.items()}
    parts={}
    for p,L in lower(U).items():
        if 13 in I:v=triple.solve((I,p,J),{0:L})
        else:v=pure.solve((I,p,J),[(0,j,x,d,q)for j,x,d,q,g in L],{0:len(L)})
        parts[str(p)]=v['b']['0']
        print(i,c,p,len(L),len(parts[str(p)]),flush=True)
    E=chain(S,U)
    V=audit(S.D,E,list(S.active))
    assert all(s or k>0 for _,s,k in V)
    o=choose_order(S,S.D)
    val=engine(S.D,E,o)
    t=total([val,*parts.values()])
    dy=total([t,{k:'-('+q+')'for k,q in old['b'].items()}])
    print('difference',i,c,dy,flush=True)
    assert not dy
    return dict(idx=i,c=c,rows=len(U),terms=len(E),rays=len(V),trees=parts,chain=val,b=t,difference=dy)
if __name__=='__main__':
    install(915)
    for a in sys.argv[1:]or ['215-6','191-0']:
        r=check(*map(int,a.split('-')))
        (results/('v20rfcyclelinear_'+a+'.json')).write_text(json.dumps(r,indent=1)+'\n',encoding='utf8')
