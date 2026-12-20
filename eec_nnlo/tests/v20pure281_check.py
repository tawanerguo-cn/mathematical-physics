"""Check the algebraic endpoint identities and the independent projection at open angles."""
import json
from v20pure281 import Set,g0,g1,d,t,J,S,x,u,v,start
from v20pure281_outer import (C,ctx,root,load,recorded,fingerprint,data,source281,
                              simple_table,transfer281,evaluate)
from v20rayaudit import audit


def rays(W):
    F=start()
    T=Set(F)
    tests=set()
    for p,H,i,j,A,B,w,r in W:
        assert min(A,B)>=0 and p-i>=-2 and i>0 and j>0
        # On each ray the minimal power of (1+u)^A is at one of the endpoints.
        for l in (0,A):
            for k in (0,B):
                factors=[(g0,-i),(g1,i-p-3),(d,j-1),(t,r),(J,-2-w-r),
                         (S,r-H),(1+x,3+p),(u,l),(v,k)]
                tests.add(T.product(factors)[1])
    vals=audit(F,tests,[4,5,3,1],False)
    assert len(vals)==13 and all(m>0 or n>0 for r,n,m in vals)
    assert all(n>=0 and m>=0 for r,n,m in vals)
    print('rays',len(vals),'minima',sorted((n,m)for r,n,m in vals),flush=True)


def check():
    ctx.prec=520
    T=data((281,))
    assert fingerprint(T)==recorded()['source']
    W,J0=source281(T)
    assert (len(W),len(J0))==(2500,290)
    rays(W)
    big=load()
    load(finite=True)
    assert big[0].nrows()==8
    table=big,simple_table(J0)
    h=C('1.003')
    a=transfer281(h,table,164,('0.25','0.5','0.75'),'1e-18')
    b=transfer281(h,table,190,('0.25','0.5','0.75'),'1e-23')
    c=evaluate(h,table,190,shift='1e-23',reg=C('2e-23'))
    diff=max(float(abs(a[g][z]/b[g][z]-1))for g in a for z in a[g])
    alt=max(float(abs(c[g]['0.5']/b[g]['0.5']-1))for g in b)
    print('two shifts',diff,'weighted vs Fuchs',alt,flush=True)
    assert diff<1e-14 and alt<1e-48
    f=json.loads((root/'results/v20pure281.json').read_text(encoding='utf8'))
    assert f['records']==2181 and f['ids']==[281] and f['powers']==list(range(-6,1))
    assert max(f['scaled_shift'].values())<1e-13
    assert max(f['M1_checks_b043'][-1]['M1_relative'].values())<1e-15
    for k in range(7):
        a,b,c=(C(f['values']['0.5'][color][k])for color in ('FFF','FFA','FAA'))
        assert abs(a-2*c)<1e-19 and abs(b+3*c)<1e-19


if __name__=='__main__':check()
