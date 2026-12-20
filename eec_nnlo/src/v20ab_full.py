"""Compute the zero-mass-subtracted primary remainder over the full unit interval."""
from v20ab_R import *
def exact_offset(z,n=144):
    # Integrate analytically in u and apply the Born three-body projection.
    t,w=gauss(n)
    p=t**3*(10-15*t+6*t*t)
    v=(1-t)**3*(1+3*t+6*t*t)
    U=v+(1-z)*p
    h=-np.log1p(-z)
    # Instead of p use a logarithmic D=1-z*p mapping near z=1.
    D=np.exp(-h*p)
    a=-np.expm1(-h*p)/z
    q=(1-z)*np.expm1(h*v)/z
    weight=w*30*t*t*(1-t)**2*h*D/z
    J=weight*a*a*q*q/(2*D**3)
    B=(1-z)*a/D
    S=z*a*q/D
    C=6*1.2020569031595942854+np.pi**2/2-9.5
    ans=0
    for m,s,y in [(1,S,B),(2,B,S)]:
        L=-np.log(s)
        T=y/q+q/y+2*s/(q*y)
        ans+=m*(J*T)@(L**3/3+1.5*L**2+(5-np.pi**2/3)*L-C)
    return float(2*ans/3)
def result(z,level,order,b,p):
    pol,F=poly(z)
    correction=exact_offset(z)
    grid=[]
    for x,wx in zip(*gauss(order)):
        d=node(z,-2*np.log(x),level,b,p)
        d['weight']=2*wx/x
        d['sub']=d['total']-np.polynomial.polynomial.polyval(-d['t'],pol)
        grid.append(d)
    residual=sum(a['weight']*a['sub'] for a in grid)+correction
    with open(ROOT/'results/EEC_CF2Tnf_decomposition.csv',encoding='utf-8') as f:
        ref=next(r for r in csv.DictReader(f) if float(r['z'])==z)
    subtotal=float(ref['subtotal_before_residual'])
    return dict(z=z,level=level,order=order,correction=correction,
        correction_GL_change=correction-exact_offset(z,88),
        R=residual,full_with_v2_others=subtotal+residual,old_subtotal=subtotal,
        old_subtotal_se=float(ref['subtotal_se']),nodes=grid,elapsed=sum(a['seconds'] for a in grid))
def run_all(level,order,zs,quad=False):
    b=bind(False);p=bind(quad,True)
    dest=ROOT/'results'/('v20ab_full_L'+str(level)+'_'+str(order)+('q' if quad else '')+'.json')
    rows=json.loads(dest.read_text(encoding='utf-8')) if dest.exists() else []
    for z in zs:
        if any(q['z']==z for q in rows):continue
        a=result(z,level,order,b,p)
        print(z,a['R'],a['full_with_v2_others'],max(abs(r['pole']) for r in a['nodes']),a['elapsed'],flush=True)
        rows.append(a)
        dest.write_text(json.dumps(rows,indent=2,allow_nan=False)+'\n',encoding='utf-8')
if __name__=='__main__':
    zs=[.5,.25,.75,.1,.9,.05,.95,.01,.99]
    run_all(int(sys.argv[1]),int(sys.argv[2]),zs,'--quadPP' in sys.argv)
