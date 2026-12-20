"""Update X,Y,h caches for the exact common c/(1-c) twist correction.
A clean run of v20jric_finish.py computes them without needing this migration."""
from v20jric_push import *
from v20rvjet_push import monadd,c
def run():
    G,Y=initialX()
    shift=((ident(c),1),(ident(c-1),-1))
    for e in G[:3]:
        M=readstage(e,results/f'v20jric_p_stage_{e.name}.json.gz')
        D={(monadd(p,shift),k):-v for (p,k),v in M.items()}
        assert len(M)==len(D)
        stash(e,D)
        print('corrected',e.name,shape(D),flush=True)
if __name__=='__main__':run()
