"""Check the transfer to the unmeasured parent against distinct Gaussian charts."""
import json
import sympy as sy
from v20rfthirteen import cases,solve,results
from v20rfthirteen_tzero import reflect
from v20rfthirteen_chain import solve as chain

def equal(A,B):
    for j in A.keys()|B.keys():
        err=sy.expand(sy.sympify(A.get(j,'0'))-sy.sympify(B.get(j,'0')))
        assert not err,(j,err)

def check():
    table=json.loads((results/'v20rfthirteen_rows.json').read_text('utf8'))
    for i,(key,data)in enumerate(cases()):
        if i==8:
            raw=data[0]
            lifted=[]
            for j,X,D,w,idx in raw:
                X,D=reflect(X,D)
                for leg in (0,2):
                    ex=tuple(y+int(h==leg)for h,y in enumerate(X))
                    lifted.append((j,ex,D,w,idx))
            value=chain((key[0],(0,4),(5,)),{0:lifted})
            equal(value,table[str(i)]['b']['0'])
            print('reflected S5 insertion',i,len(raw),len(lifted),'equal',flush=True)
        if i in (50,232):
            small={0:data[0]}
            if str(i)in table and table[str(i)]['method']=='chain primitive':
                value=table[str(i)]['b']['0']
            else:value=chain(key,small)
            ref=solve(key,small,show=True)
            equal(value,ref['b']['0'])
            print('Gaussian chart',i,len(small[0]),ref['method'],'equal',flush=True)
        if i>=232:break
if __name__=='__main__':check()
