"""Recompute one complete finite projection without reading archived H4 or H5."""
from v20cms_summary import read_json,assemble
from v20cms_four import h4c
from v20cms_sphere import h5
from v20cms import guard,save,json
def evaluate(level=1):
    if not isinstance(level,int)or level<1:raise ValueError
    n,m=6+2*level,5+level
    cut4=h4c(n,smooth=(2,))
    cut5=h5(m,energy=1)
    H3=float(read_json('v20hard_c')['decimal']['S'])
    return dict(level=level,primary=assemble(H3,cut4,cut5),four=cut4,five=cut5)
if __name__=='__main__':
    import argparse
    cmd=argparse.ArgumentParser()
    cmd.add_argument('--level',type=int,default=1)
    a=cmd.parse_args();guard()
    ans=evaluate(a.level);save('_run_'+str(a.level),ans);print(json.dumps(ans,indent=1))
