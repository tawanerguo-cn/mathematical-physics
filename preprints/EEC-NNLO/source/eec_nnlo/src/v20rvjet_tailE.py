"""Isolate individual hard pentagon families with the direct angular-free tail integral."""
import v20pentail as p
import v20jpent_master as m
from v20jpent_assemble import files,combine,base,read
from v20rvjet_pfan import selected
from unittest.mock import patch
import sympy as s,json
def only(det,key):
    c,E,j=key
    return m.primitive(c,E,j)[1]
def run(c='FFF',N=2,det=1):
    d={}
    for E in selected(c):
        if not m.primitive(c,E,det)[1]:continue
        key=c,E,det
        with patch.object(m,'full0',only):
            try:T=p.coeffs(key,det)
            except AssertionError as err:
                print('unsupported',E,err,flush=True);continue
        z=[]
        for k,(L,P)in enumerate(T):
            if P.is_zero:continue
            try:z.append(p.evaluate(key,det,k,N=N,show=False)['b'])
            except Exception as exc:
                print('failed',E,k,repr(exc),flush=True);break
        else:
            ans=combine(z)
            print(E,det,{i:t*16 for i,t in ans.items()if t},flush=True)
            d[str(E)]=ans
            (base/f'v20rvjet_tailE_{c}_{det}_{N}.json').write_text(json.dumps(d,indent=1,default=str)+'\n',encoding='utf8')
def single(c='FFF',E=(3,5,10)):
    """Restore the detector-specific maximal remainder without pivoting the Gram factor."""
    out={}
    path=base/('v20rvjet_tailE_single_'+c+'_'+'_'.join(map(str,E))+'.json')
    for det in range(3):
        if not m.primitive(c,E,det)[1]:continue
        key=c,E,det
        with patch.object(m,'full0',only):
            T=p.coeffs(key,det)
        for k,(_,u)in enumerate(T):
            if u.is_zero:continue
            z=p.evaluate(key,det,k,N=7,show=False)
            out[str(det)+'_'+str(k)]=z
            print('tail',det,k,z['rank'],flush=True)
    path.write_text(json.dumps(out,indent=1,default=str)+'\n',encoding='utf8')
    return combine([q['b']for q in out.values()])

if __name__=='__main__':
    import sys
    if '--ten'in sys.argv:single()
    else:run(sys.argv[1]if len(sys.argv)>1 else 'FFF',int(sys.argv[2])if len(sys.argv)>2 else 2,int(sys.argv[3])if len(sys.argv)>3 else 1)

