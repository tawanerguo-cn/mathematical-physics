"""Build the complete non-singlet gamma* -> qqbar gg bare one-loop x tree table."""
from v4g_trace import *
from v4g_closed import closed
from itertools import chain
from hashlib import sha256
import argparse

def save(data):
    name='v4g_kernel.json.gz'
    temp=name+".tmp"
    serialize(data,temp)
    (ROOT/"results"/temp).replace(ROOT/"results"/name)
    m=Counter();n=Counter();nD=Counter();terms=0
    for (col,e,l),P in data.items():
        if not any(P.values()):continue
        m[col]+=1;n[len(l)]+=1
        nD[col]=max(nD[col],max(p for p,q in P.items() if q))
        terms+=sum(map(len,P.values()))
    metadata=dict(rows=sum(m.values()),terms=terms,by_color=m,by_cycle_edges=n,maximum_D_degree=nD,
        sha256_decompressed=sha256(gzip.open(ROOT/'results'/name,'rb').read()).hexdigest())
    (ROOT/'results'/'v4g_stats.json').write_text(json.dumps(metadata,indent=2,sort_keys=True)+'\n')

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--uncombined',action='store_true',help='contract the pure-gluon color traces after kinematic reduction')
    args=parser.parse_args()
    save(compute(chain(sew() if args.uncombined else compressed(),closed())))
