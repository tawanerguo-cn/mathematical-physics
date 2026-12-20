from v19rv_integral import *
angles=['0.01','0.05','0.1','0.25','0.5','0.75','0.9','0.95','0.99','C_parameter']
def norm(h):
    b=h-1
    return mp.exp(-3*mp.euler*b)*mp.cospi(b)*mp.gamma(2*h)*mp.gamma(h)**3/(h*mp.gamma(4*h)*mp.gamma(3*h))*mp.beta(3*h,2*h)/mp.beta(2*h,2*h)
def trial(arg):
    n,r,N,j=arg
    mp.dps=48;ctx.prec=198
    b=mp.mpf(r)*mp.expjpi(mp.mpf(2*j)/n);h=1+b
    t=sums(C(str(h.real),str(h.imag)),N,table2())
    S=defaultdict(mp.mpc)
    for (c,k),v in t.items():S[c]+=asmp(v)
    vals={}
    for s in angles:
        M=norm(h)*(shape(h,mp.mpf(s))if s!='C_parameter'else asmp(weighted(h,N+40)[2]))
        vals[s]={c:w*M for c,w in S.items()}
    return b,vals
def run():
    mp.dps=48
    out=[]
    with Pool(3) as pool:
        for n,r,N in [(20,'.024',76),(28,'.014',106)]:
            R=pool.map(trial,[(n,r,N,j)for j in range(n//2+1)])
            data={s:{c:[mp.fsum((1 if j in (0,n//2)else 2)*(v[s][c]*b**k).real for j,(b,v)in enumerate(R))/n for k in range(6,-1,-1)]for c in R[0][1][s]}for s in angles}
            print(n,{c:[float(x)for x in V]for c,V in data['0.5'].items()},flush=True)
            out.append(data)
    dev=max(abs(x-y)/(1+abs(y))for s in angles for c in data[s]for x,y in zip(out[0][s][c],data[s][c]))
    print('scaled',dev,flush=True)
    (root/'results/v19rv_answer.json').write_text(json.dumps(dict(scope='bare RV original rows with 1+3 separated detector pairs only, no UV counterterm; Born, b=-epsilon',powers=list(range(-6,1)),values=data,scaled=dev),default=str,indent=1)+'\n')
if __name__=='__main__':run()
