"""Baseline endpoint-oriented maps, then radial residue checks."""
from v20ab_reangle import *
import v20ab_pureangles as pure
def run(z):
    pure.run(z)
    for i in (1,2):
        if not ppad.path(z,i).exists():ppad.run(z,i)
    rerun(z,0,0,0)
    v=combo(z)
    print(z,'sum',v['FFf'],v['pole_error'],flush=True)
    return v
if __name__=='__main__':
    for arg in sys.argv[1:]:run(float(arg))
