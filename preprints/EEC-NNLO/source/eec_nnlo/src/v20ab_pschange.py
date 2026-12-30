"""Rational pullback over g,A0,t,lambda, removing exact detector powers."""
from v20ab_psbasis import *
def second(poly):
    freq=int(poly.degrees()[1])
    D=1-t*r
    J=s*r+t*g*(1-r)
    rows=[{} for j in range(freq+1)]
    for v,c in poly.terms():
        i,j,k,m=map(int,v)
        rows[j][i,0,k,m]=int(c)
    out=0
    # Binary polynomial tree, Q_i(Y)=P_{2i}(Y^2)+Y P_{2i+1}(Y^2)
    # Here Y=J/D. Equalize the degree by homogenization.
    rows=[R.from_dict(v) for v in rows]
    A=J;B=D
    den=1
    while len(rows)>1:
        if len(rows)%2:rows.append(0)
        rows=[p*B+q*A for p,q in zip(rows[::2],rows[1::2])]
        A=A*A;B=B*B
        den*=2
    out=rows[0]//D**(den-1-freq)
    count={'D':freq}
    for name,poly in [('s',s),('R',1-g*t),('m',g),('A0',r),('B0',1-r),('C0',r-g),
                      ('M2',(1+g-2*r)**2+4*g),('D',D)]:
        while True:
            q,err=divmod(out,poly)
            if err:break
            out=q;count[name]=count.get(name,0)-1
    return out,count
def makeP(src):
    raw=first(src)
    dest=ROOT/'build/v20ab_pspol'
    dest.mkdir(exist_ok=True,parents=True)
    for k,(poly,count,Q) in raw.items():
        st=time.time()
        out,d=second(poly)
        for a,b in d.items():count[a]=count.get(a,0)+b
        print('=>',k,len(out),out.degrees(),count,round(time.time()-st,2),flush=True)
        data=dict(Q=Q,den=count,p=[[*map(int,v),int(c)] for v,c in out.terms()])
        (dest/(src+k+'.json')).write_text(json.dumps(data,separators=(',',':')),encoding='utf-8')
if __name__=='__main__':
    for src in sys.argv[1:]:makeP(src)
