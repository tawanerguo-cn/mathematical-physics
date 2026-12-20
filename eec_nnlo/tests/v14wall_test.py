from v14wall_run import *
from v14wall_sector import normal,contour

def check():
    rows=json.loads((root/'results/v14wall.json').read_text())
    for s,row in rows['points'].items():
        a=analytic(float(s))
        assert scaled(a,row['series'])<2e-11
        assert scaled(np.array(row['ordered50'])[:,:3],a)<2e-11
        assert row['change_sector']<2e-8 and row['lo_check']<2e-11
        assert abs(a[1,0]-3*a[3,1])<1e-11*(1+a[1,0])
    for row in rows['tests']:
        q=local(*row['input'])
        assert q['scaled']<5e-10 and abs(q['numeric']/q['jac']-1)<1e-9
    v=compute(.5,28)
    assert scaled(v,np.array(rows['points']['0.5']['ordered50']))<1e-7
    for z in (.01,.5,.99):
        err=scaled(contour(z,13,28,.065),compute(z,13))
        print("same-grid complex-u contour check",z,err)
        assert err<2e-7
    with mp.workdps(40):
        def norm(u):
            h=1+u
            return (1+2*u)**2*(mp.exp(-mp.euler*u)*mp.gamma(h)/mp.gamma(2*h))**3/mp.beta(h,h)
        assert scaled(normal(),np.array(mp.taylor(norm,0,4),float))<1e-14
    print('v14 independent angular J: map, LO sum, normalization, Euler series and sector checks passed')
if __name__=='__main__':check()
