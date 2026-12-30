"""Evaluate only the exceptional degree-zero weight functional, through weight seven."""
from v20jric_lastend import *
import v20jric_exact as ie
from v20jric_seven import word as euler7
import v20rvjet_rat, v20rvjet_ibnd, v20rvjet_acond, v20rvjet_period, v20jetpair_exact
import v20jric_lastbnd
from v20jric_rend import dpseudo,solve,split

def extend():
    for m in (v20rvjet_rat,v20rvjet_ibnd,v20rvjet_acond,v20rvjet_period,v20jetpair_exact,v20jric_lastbnd):
        m.N=7
    v20rvjet_rat.reg.cache_clear()
    v20jetpair_exact.mzv.cache_clear()
    v20rvjet_period.word.cache_clear()
    v20rvjet_period.letters.cache_clear()
    ie.alternating6=lambda:euler7
    ie.letter.cache_clear()

def projection():
    tau=time.time()
    extend()
    A,V=vboundary(1)
    print('seven boundary',len(V),round(time.time()-tau,2),flush=True)
    U,X,Z,F=vlift(1)
    M=tuple(map(mat,F));d=M[0].nrows()
    A0=dpseudo(M[0])
    data=json.loads(vpath('v',1).read_text(encoding='utf8'))
    R=[Mat(1,d)for i in range(3)]
    for i,g,v in data['rows']:
        if v[0]!='0':R[i//d][0,i%d]+=Q(v[0])
    assert not R[1]
    seed=[split(z)for z in V]
    C=[]
    print('projection',d,round(time.time()-tau,2),flush=True)
    path=results/'v20jric_last_K1.json'
    old=json.loads(path.read_text(encoding='utf8'))
    for h in range(8):
        val=[]
        for c,x in seed[h].items():
            w=(R[0]*solve(M[0],A0,x))[0,0]
            if w:val.append(c*s.Rational(str(w)))
        for k in range(h):
            for c,x in seed[h-1-k].items():
                def addwords(w,y):
                    if len(w)==k:
                        for i in (0,2):
                            q=(R[i]*y)[0,0]
                            if q:val.append(c*s.Rational(str(q))*ie.letter((i,)+w))
                        return
                    for i,f in enumerate(M):
                        z=f*y
                        if z:addwords((i,)+w,z)
                addwords((),x)
        out=s.expand(s.Add(*val))
        if h<7:
            ref=sum(s.Rational(v[0])*s.sympify(old[h][i])for i,g,v in data['rows']if v[0]!='0')
            assert s.expand(out-ref)==0
        C.append(str(out))
        print('weighted',h,len(val),str(out)[:140],round(time.time()-tau,2),flush=True)
    (results/'v20jric_last_seven_projection.json').write_text(json.dumps(C,indent=1)+'\n',encoding='utf8')
if __name__=='__main__':projection()
