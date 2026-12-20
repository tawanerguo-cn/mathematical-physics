"""Interchange the two hard-energy labels for the q^{-1} g=0 family."""
from v20jreik_i2_run import *

def run():
    ans={}
    for E in ((5,13),(5,9,13),(5,12,13)):
        u0=raws()['FAA',E]
        allc={}
        for c in COLORS:
            if (c,E)not in raws():continue
            v=raws()[c,E]
            q=v.leading_coefficient()/u0.leading_coefficient()
            assert v==u0*q
            allc[c]=s.Rational(str(q))
        ans[tag(E)]={c:{}for c in allc}
        for j in range(3):
            with contextlib.redirect_stdout(io.StringIO()):
                u=direct(E,j,'FAA')
                v=direct(E,j,'FAA',True)
            assert all(not s.expand(u[k]-v[k])for k in u)
            for c,q in allc.items():ans[tag(E)][c][j]={k:s.expand(q*y)for k,y in u.items()}
            print(E,j,u[-4],allc,flush=True)
    write('v20jreik_i2_q.json',ans)

if __name__=='__main__':run()

