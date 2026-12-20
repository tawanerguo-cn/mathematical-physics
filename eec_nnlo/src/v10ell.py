from v9ellpole import rrblocks,Q,root,json,np
from flint import fmpq_mpoly_ctx
from time import time
from functools import lru_cache
E=(5,10,20,24,29,30)
T=fmpq_mpoly_ctx.get(('a','b','c','S','w','y','A','B','C','D','e'))
a,b,c,S,w,y,A,B,C,D,e=T.gens()
O=T.constant(0);I=T.constant(1)
sub=(c,a*w*A,a*y*C,a*(1-w*A-y*C),b*w*D,b*y*B,b*(1-w*D-y*B),S*(w+y-1),S*(1-y),S*(1-w))
def get():
    pol={k:O for k in ('FFF','FFA','FAA')}
    for k,f,den,p in rrblocks('RRg'):
        if tuple(sorted(den))!=E: continue
        pol[k]+=p.compose(*sub)*sum(v*(-e)**j for j,v in enumerate(f.coeffs()))
    return pol
if __name__=='__main__':
    d=get()
    for k,p in d.items():
        print(k,len(p),p.degrees(),len(p.subs({3:0})),len(p.subs({6:0,7:0})))
        print('angular',sorted(set(q[6:10] for q,v in p.terms())))
    print('cross ratio',len(d['FFA']+d['FFF']),len(d['FAA']+d['FFA']/2))
    (root/'results/v10ell.json').write_text(json.dumps({k:[[list(map(int,q)),str(v)] for q,v in p.terms()] for k,p in d.items()},indent=None)+'\n')
