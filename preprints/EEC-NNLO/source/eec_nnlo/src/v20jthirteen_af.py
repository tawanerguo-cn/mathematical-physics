"""Re-evaluate only the I=13 forest rows in the FAf matched table."""
import json
import time
import sys
import gc
import sympy as sy
import v20jthirteen as j
from v20jthirteen_axes import axis

source=j.results/'v20jaf_matched.json'
output=j.results/'v20jthirteen_af.json'


class IndependentParent(j.Geometry):
    pair=(0,8)
    def lean(self,T):
        D,E=super().lean(T)
        return axis(D,E,self.pair,self.vars)


class IndependentChain(j.BothFractions):
    _angular=j.Geometry._angular


def solve(k,show=False):
    I,p,J=k
    data={4:j.cases(4)[k]}
    if p==(0,1):
        return j.solve(k,data,kind=IndependentParent,show=show)[4]
    if p==(2,4):
        return j.solve(k,data,kind=j.ShiftParentFraction,show=show)[4]
    if p==(1,4) and J in ((),(13,)):
        return j.solve(k,data,kind=IndependentChain,show=show)[4]
    if p==(3,4):
        return j.solve(k,data,kind=j.RatioFraction,show=show)[4]
    return j.raw_ray(k,data,scaled_mode=True,show=show)[4]


def diff(b,a):
    z={m:sy.expand(sy.sympify(b.get(m,'0'))-sy.sympify(a.get(m,'0'))) for m in set(b)|set(a)}
    return {m:str(z[m]) for m in sorted(z,key=int) if z[m]}


def main():
    j.ctx.cap=max(15,j.ctx.cap)
    rows=[r for r in json.loads(source.read_text(encoding='utf8'))['rows'] if 13 in r['I']]
    ref={j.rowkey(r):r for r in rows}
    assert len(ref)==len(rows)==21 and sum(v['count']for v in rows)==756
    assert all(j.selected(k) for k in ref)
    bank={j.rowkey(r):r for r in json.loads(output.read_text(encoding='utf8'))['rows']} if output.exists() else {}
    def emit():
        assert set(bank)<=set(ref)
        for k,r in bank.items():
            assert r['count']==ref[k]['count'] and r['id']==ref[k]['id']
            assert not ref[k]['possible_faces']
            r['delta_b']=diff(r['b'],ref[k]['b'])
        old=j.sumrows([ref[k]for k in bank])
        new=j.sumrows(list(bank.values()))
        delta=[str(sy.expand(sy.sympify(x)-sy.sympify(y))) for x,y in zip(new['epsilon'],old['epsilon'])]
        data=dict(source=source.name,complete=set(bank)==set(ref),mismatches=sum(bool(r['delta_b']) for r in bank.values()),
                  powers=list(range(-5,2)),delta_epsilon=delta,total=new,rows=list(bank.values()))
        tmp=output.with_suffix('.new')
        tmp.write_text(json.dumps(data,indent=2)+'\n',encoding='utf8')
        tmp.replace(output)
        return data
    failures=[]
    for i,r in enumerate(rows):
        k=j.rowkey(r)
        if k in bank:continue
        start=time.monotonic()
        print(i,k,r['count'],flush=True)
        try:
            w=solve(k,'--show' in sys.argv)
        except Exception as exc:
            print('defer',repr(exc),flush=True)
            failures.append((i,k,repr(exc)))
            continue
        bank[k]=w
        emit()
        print('ok',i,w['method'],w['delta_b'],round(time.monotonic()-start,2),flush=True)
        gc.collect()
    T=emit()
    print('done',len(bank),T['total']['count'],T['mismatches'],T['delta_epsilon'],failures,flush=True)


if __name__=='__main__':
    main()
