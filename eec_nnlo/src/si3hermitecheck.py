"""Numerical check of the exact Hermite-reduced simple-pole solution."""
from si3gpl import ROOT,solve,json,mp
def run(z="0.5",m=114,dps=78,tag="1_2",suffix=""):
    h=json.loads((ROOT/f'results/si3hermite_{tag}.json').read_text())
    mp.dps=52
    a=mp.mpf(solve(z,m,dps,hermite=h).mid().str(50,radius=False))
    r=json.loads((ROOT/'results/si3gplcheck.json').read_text())
    row=next(i for i in r if str(i['z'])==z)
    b=mp.mpf(row['values'][-1]['mid'])
    c=mp.mpf(row['series'])
    d=dict(z=z,N=m,dps=dps,hermite=str(a),unreduced=str(b),spectrum=str(c),diff=str(abs(a-c)))
    print(d)
    assert abs(a-c)<mp.mpf('1e-22')
    (ROOT/f'results/si3hermitecheck{suffix}.json').write_text(json.dumps(d,indent=2)+'\n')
if __name__=='__main__':
    run()
    run('0.01',152,96,'1_100','_small')
