"""Save the three E families after an exact interchange of the two hard axes."""
from v20jreik_i2 import *
from v20jpent_full import raws
import contextlib,io

COLORS=('FFF','FFA','FAA')
def tag(E):return '_'.join(map(str,E))

def ratios(E):
    t=raws()['FFF',E]
    D={}
    for c in COLORS:
        v=raws()[c,E]
        q=v.leading_coefficient()/t.leading_coefficient()
        assert v==t*q
        D[c]=s.Rational(str(q))
    return D

def load(name):
    return json.loads((results/name).read_text(encoding='utf8'))

def write(name,data):
    (results/name).write_text(json.dumps(data,indent=1,default=str)+'\n',encoding='utf8')

def compute():
    answer={tag(E):{c:{}for c in COLORS}for E in LIST}
    for j in (2,0,1):
        for E in LIST:
            with contextlib.redirect_stdout(io.StringIO()):
                u=direct(E,j)
                v=direct(E,j,reverse=True)
            assert len(u)==len(v)==8 and all(not s.expand(u[k]-v[k])for k in u),(E,j)
            for c,q in ratios(E).items():
                answer[tag(E)][c][j]={k:s.expand(t*q)for k,t in u.items()}
            print('verified',E,j,u[-4],ratios(E),flush=True)
    write('v20jreik_i2.json',answer)

def join():
    g0=load('v20jreik_i2.json')
    g1=load('v20jpent_auditi2.json')
    out={}
    for E in LIST:
        T=tag(E)
        for c,q in ratios(E).items():
            old=load('v20jpent_'+c+'_'+T+'_cut2all.json')
            def series(A,n):return sum(s.sympify(d.get(str(n),0))for d in A.values())
            new={n:s.expand(series(g0[T][c],n)+q*series(g1[T],n))for n in range(-6,2)}
            delta={n:s.expand(new[n]-s.sympify(old.get(str(n),0)))for n in range(-6,2)}
            out[c+'_'+T]=dict(new=new,delta=delta)
            print(c,T,new[-4],delta[-4],flush=True)
    write('v20jreik_i2_compare.json',out)

if __name__=='__main__':
    import sys
    if 'join' not in sys.argv:compute()
    join()

