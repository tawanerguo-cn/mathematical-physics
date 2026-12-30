"""Approach physical intersecting faces along unequal positive rays after fixing z."""
from v18flow import *
def value(sec,axes,logs,z):
    b=T('.035')
    acc=Counter()
    for w,v,A in face(sec,axes,logs,(.32,-.37,.62),None,z):
        for (c,k),p in A.items():acc[c]+=w*np.exp(b*v)*(-b)**k*p
    return acc
def run():
    out=[]
    for j in (1,5,17):
        sec=list(sectors())[j]
        axes=[k for k,v in enumerate(sec[-1])if v in (0,1,3,4,7)]
        logs=np.array([-.93,-.6,-.77,-.58,-.9,-1.1])
        for z in ('.01','.5','.99'):
            ref=value(sec,axes,logs,z)
            R=[]
            for tau in [-5,-9,-12]:
                x=logs.copy();x[axes]+=tau
                v=value(sec,[],x,z)
                err=max(abs(v[c]-ref[c])for c in v)/max(map(abs,ref.values()))
                R.append(float(err))
            print(j,z,R,flush=True)
            out.append(dict(sector=j,z=z,relative=R))
    (root/'results/v18flow_check.json').write_text(json.dumps(out,indent=1)+'\n')
if __name__=='__main__':run()
