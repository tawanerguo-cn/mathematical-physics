"""Exact regression against a direct one-scale integral and independent
two-dimensional Gauss checks for the inner loop master reduction."""
from collections import defaultdict
import json,gzip,hashlib
from v20r01_project import selected,project
from v20r01_reduce import xstage,Pstage,coeff
from v20r01_sum import answer
from v20r01_numeric import alphas,energy,exterior
from v20r01_source import folder
from v20input import results
from v20r01_de import F,PDE,s
import v20rmv_one as old

def one_scale():
    # All one-scale lanes shared with v20rmv_one.
    groups=[g for g,m in old.selected()if m==1]
    rows=[a for a in selected()if a[0]in groups]
    assert len(rows)==len(groups)==8
    D=defaultdict(dict)
    for (c,k,i),v in project(rows,0).items():D[c,k][i]=v
    Y=answer([((c,k,j,i),w)for (c,k),v in D.items()for (j,i),w in Pstage(xstage(v)).items()])
    Q=old.laurent(old.sums(groups,0)[0])
    for c,k,d,h,t in Y:
        assert d==0
        Q[c,2,k,h]-=s.sympify(t)
    assert not any(Q.values()),[(k,v)for k,v in Q.items()if v]
    return dict(groups=groups,nonzero_coefficients=len(Y),mismatches=0)

def curve():
    f,P=s.symbols('f P')
    x=[f,f-1,f-1/P,f-1+1/P]
    K=s.zeros(5);L=s.zeros(5)
    for a,M in zip(x,F):
        K+=a.diff(f)*M/a
        L+=a.diff(P)*M/a
    # Once the total is collected the full x-connection obeys flatness.
    L+=PDE[0][:5,:5]/P+PDE[1][:5,:5]/(P-1)
    # Reconstruct the pure P residues before Gauss-Manin transport.
    L+=F[2]/P
    assert (K*L-L*K).applyfunc(s.cancel)==s.zeros(5)
    D=dict(negative_power_groups=0,negative_power_identities=0)
    W=defaultdict(dict)
    for (c,k,j,i),z in coeff(0):
        if k<-1:W[c,k][j,i]=z
    for k,V in W.items():
        assert set(V)=={(1,5),(1,7),(1,8)}
        assert not (V[1,7]-2*V[1,5])and not (V[1,8]+4*V[1,5])
        D['negative_power_identities']+=1
    D['negative_power_groups']=len(W)
    return D

def checkpoints():
    p=folder(0)
    rays=list(selected())
    assert len(rays)==len({g for g,*_ in rays})==240
    groups=[]
    for g,i,E,N,I,q in rays:
        with gzip.open(p/f's{g}.gz','rt',encoding='utf8')as fp:
            row=json.loads(next(fp))
            assert row[:7]==[g,i,list(E),list(N),list(I),q,0]
        with gzip.open(p/f'f{g}.gz','rt',encoding='utf8')as fp:
            assert json.loads(next(fp))==[g,0]
        groups.append([g,i,row[7]])
    def rec(path):
        return [path.name,path.stat().st_size,hashlib.sha256(path.read_bytes()).hexdigest()]
    ledger=dict(maximum=0,ray_fields=['family','ray','source_terms'],rays=groups,
                files=[rec(path)for path in sorted(p.glob('*.gz'))],
                output=rec(results/'v20r01_sum.json'))
    (results/'v20r01_index.json').write_text(json.dumps(ledger,separators=(',',':'))+'\n',encoding='utf8')
    return dict(groups=len(groups),source_terms=sum(g[-1]for g in groups),files=len(ledger['files']))

def main():
    loop=alphas()
    pair=[energy(28),energy(48)]
    assert loop['max_scaled_error']<1e-10 and pair[-1]['max_scaled_error']<1e-10
    sphere=[exterior(g,.2,32)for g in (91,92,244,701)]
    assert max(q['max_scaled_error']for q in sphere)<1e-9
    data=dict(one_scale=one_scale(),algebra=curve(),lanes=len(list(selected())),
              mixed_loop=loop,energy=pair,raw_circle=sphere,coverage=checkpoints())
    print(data,flush=True)
    (results/'v20r01_check.json').write_text(json.dumps(data,indent=1)+'\n',encoding='utf8')
if __name__=='__main__':main()
