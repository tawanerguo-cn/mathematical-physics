"""Second reflection, lower-rank remnants of the central pentagons."""
from v20rfseven_guard import install
if __name__=='__main__':install(885)
from v20backdual_nested import *
from v20backgap12_recast import regroup,new
def solve_extra(k,wanted=()):
    for fs,rows in sorted(regroup(new(k)).items()):
        if len(fs)!=3:continue
        tag=gauss.tag(fs)
        if wanted and tag not in wanted:continue
        h=array(k,tag,fs,rows)
        print('second',k,tag,len(h[-1]),flush=True)
        fn={C12:solve,TAG:solve27,TAGN:solveN}[tag]
        v=fn(h)
        write(f's_{k}',tag,v)
        print('result',k,tag,len(v),formula(v)['0'],flush=True)
if __name__=='__main__':
    for k in (3,2):solve_extra(k,sys.argv[1:])
