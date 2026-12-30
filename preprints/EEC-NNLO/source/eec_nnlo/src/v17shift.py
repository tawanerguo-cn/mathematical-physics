"""Whole-torus finite differences tested by an independent full (5,6) integration."""
from v16linked import np,mp,pref,root,json

def evaluate(z,delta,lam,span):
    # Integrate in the logarithms of u=x/(1-x), v=p/(1-p), rho/(1-rho)
    grid=np.arange(-span,span+.001,delta)
    y=np.arange(-22,22+.001,delta)
    points=[]
    for i,j in [(0,0),(1,0),(0,1),(1,1)]:
        w=grid[:,None]+(i+j)*lam;u=np.exp(w);v=np.exp(grid[None,:]+j*lam)
        x=u/(1+u);p=v/(1+v)
        base=(-1)**(i+j)*p/((1+u)*(1+v))**2
        log=grid[:,None]-3*np.log1p(u)-2*np.log1p(v)
        points.append((x,p,base,log))
    raw=np.zeros(3)
    for l in y:
        rho=1/(1+np.exp(-l));t=z*rho;a=1-t
        L=np.log(z*(1-z)*rho**2*(1-rho)**4/a**2)
        weight=rho**3*(1-rho)**3/a**2
        f=g=h=0
        for x,p,base,log in points:
            W=base/(a*x+t*p)
            f=f+W;g=g+W*log;h=h+W*log**2/2
        raw+=weight*np.array([f.sum(),g.sum()+L*f.sum(),h.sum()+L*g.sum()+L**2*f.sum()/2])
    norm=np.array(mp.taylor(lambda b:pref(1+b)/(2+2*b),0,2),float)
    return np.convolve(np.convolve(norm,[1,lam,5*lam**2/12]),raw)[:3]*delta**3/lam**2
def run():
    mp.dps=30
    ref=json.load(open(root/'results/v16linked.json'))['points']
    out={}
    for angle in ('0.01','0.5','0.99'):
        out[angle]=[]
        for delta,lam,span in [(.55,.81,34),(.37,1.26,42)]:
            v=evaluate(float(angle),delta,lam,span)
            a=np.array(ref[angle]['analytic_b'],float)
            dev=max(abs(v-a)/(1+abs(a)))
            print(angle,delta,lam,v,dev,flush=True)
            out[angle].append(dict(delta=delta,log_ratio=lam,span=span,value=v.tolist(),scaled=dev))
    (root/'results/v17shift.json').write_text(json.dumps(out,indent=1)+'\n')
if __name__=='__main__':run()
