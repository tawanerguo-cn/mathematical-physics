"""Re-evaluate all internal bubbles and triangles using the box contour and the new angle series."""
from v20rv_fp import *
from v20rv_mrun import path as oldpath
def check():
    ctx.prec=254
    b=C('.024');T=table()
    ref=json.loads(oldpath(18,'0.024',100,0).read_text(encoding='utf-8'))['values']
    old={s:{c:C(*v)for c,v in data.items()}for s,data in ref.items()}
    c1=nonbox(b,T)
    c2=corr_nonbox(b,T,M=22,taps=10)
    for i,x in enumerate(['M0','M1']):
        old[x]={c:c1[c][i]+c2[c][i]for c in allcols}
    old['C_openFP']={c:old['C_parameter'][c]+c2[c][2]for c in allcols}
    v=nonbox_mb(b,T)
    q=Mat(len(observables),len(allcols))
    gl=[arb.legendre_p_root(19,i,weight=True)for i in range(19)]
    def add(t,w,n=None,slope=None,real=True):
        nonlocal q
        for i,D in v(t).items():
            A=pieces(b,t,i,97)
            if slope==4:A[0]=(A[0][0],P([]))
            anchor=[n-4+int(i==2)if n is not None else None,-1,0,3-n if n is not None else None]
            F=projected(A,b,anchor)
            term=Mat([[w*f]for f in F])*Mat([[D[c]for c in allcols]])
            q+=Mat([[2*x.real for x in a]for a in term.tolist()]) if real else term
    for a,d in [(0,.25),(.25,.75),(.75,1.75),(1.75,3.75),(3.75,7.75),(7.75,15.75)]:
        for x,w in gl:
            t=C('3.7',((d-a)*x+a+d)/2)
            add(t,w*(d-a)/(4*C.pi()))
    for j in [4,5,6]:
        for n in [2,3]:
            for k in range(6):
                r=b*(C(0,2*k)*C.pi()/10).exp()/128
                add(n+j*b+r,-r/10,n,j,k not in (0,5))
    ans={s:dict(zip(allcols,row))for s,row in zip(observables,q.tolist())}
    dev={s:{c:float(abs(x-old[s][c])/(1+abs(old[s][c])))for c,x in row.items()}for s,row in ans.items()}
    print('scaled',dev,flush=True)
    (root/'results/v20rv_fpcheck.json').write_text(json.dumps(dict(b='.024',scope='696 non-box internal pairs, acb direct boost moments versus contour Frobenius',scaled=dev,values={s:{c:v.real.mid().str(24,radius=False)for c,v in row.items()}for s,row in ans.items()}),indent=1)+'\n',encoding='utf-8')
if __name__=='__main__':check()

