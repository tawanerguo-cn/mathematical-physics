"""Direct XY projection of the nontrivial FFF - 2 FAA kernel, independent of w,u,t."""
from v20jric_dx import solve1,results,json,s
from v20jpent_rpole import rpole
def run():
    T=[(pw,nu,eta,A,'r' if hf else 0,cf)for pw,nu,eta,A,hf,cf in rpole(1)]
    a,b=[solve1(t,T,'dxcheck')for t in (0,'r')]
    ref=json.loads((results/'v20jric_rpole_cut1.json').read_text(encoding='utf8'))
    assert all(not s.expand(a[k]+b[k]-s.sympify(ref[str(k)]))for k in a)
    print('FFF - 2 FAA exact checks',len(a))
if __name__=='__main__':run()
