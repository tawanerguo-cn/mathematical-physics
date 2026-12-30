"""Checkpointed exact evaluation of RR z**(N-1+3b), two poles meeting detector pair 01."""
from v20rfbeam_core import (sources,display,reduce,system,ex,j2,jm,Q,Counter,defaultdict,
                            time,json,colors,results,P2,P3,PM)
import argparse,gc
import sympy as s
from hashlib import sha256
from v20rfour import degree

powers=list(range(-7,1))
def path(tag):return results/('v20rfbeam'+tag+'.json')
def load(tag):return json.loads(path(tag).read_text(encoding='utf8'))
def save(tag,data):
    dst=path(tag)
    tmp=dst.with_suffix('.part')
    tmp.write_text(json.dumps(data,indent=1,default=str,ensure_ascii=False)+'\n',encoding='utf8')
    tmp.replace(dst)

def fingerprint(key,t):
    return sha256(json.dumps([key,t],separators=(',',':')).encode()).hexdigest()

def run(order=1,kind=None,verbose=False,check=False):
    prefix='_test' if check else ''
    tag=prefix+f'_rows_{order}'
    records=load(tag)if path(tag).exists()else {}
    todo=list(sources(order))
    assert len(todo)==len({display(k)for k,t in todo})
    if order==1:assert len(todo)==63 and sum(len(t)for k,t in todo)==19957
    def method(k):
        idx,I,J,p,c=k
        if not check:return None
        if p!=P2:return False
        if J in ((),(5,),(7,),(7,7),(5,7),(5,7,7)):return 'tri'
        if J==(9,):return 'moving'
        return False
    start=time.monotonic()
    for k,t in sorted(todo,key=lambda r:(len(r[0][3]),len(r[1]),r[0])):
        name=display(k)
        if kind and name not in kind:continue
        m=method(k)
        if m is False:continue
        sig=fingerprint(k,t)
        if name in records:
            assert records[name]['input_sha256']==sig
            continue
        now=time.monotonic()
        stats,L=reduce(k,t,order,m,verbose)
        row=dict(key=k,**stats,input_sha256=sig,rows=L)
        records[name]=row
        save(tag,records)
        print(name,len(t),stats['final_rows'],stats['min_order'],round(time.monotonic()-now,2),
              round(time.monotonic()-start,2),flush=True)
        gc.collect()
    return records

def evaluate_block(kind,rec):
    from v20ray import projector
    from v20jbeam_move_exact import fmat
    # The rational reduction contains five periods and a common b^-2.
    # Discard b^0 in the rational row only after checking that it vanishes.
    pairs={}
    for name,row in rec.items():
        if row['kind']!=kind:continue
        for j,l,L in row['rows']:
            assert not Q(L[0]) and len(L)==8
            pairs[name,j,l]=list(map(Q,L[1:]))
    if not pairs:return {}
    F=system(kind)
    if kind in ('plain','reverse'):
        _,base=j2.base2(kind=='reverse')
        v=ex.result(F,pairs,base,(5,6))
    elif kind=='moving':
        P,D,d=projector(fmat(F[0]))
        assert d==2
        v=ex.result(F,pairs,jm.initial(F),drazin=(P,D))
    else:
        assert kind=='tri'
        v=ex.result(F,pairs)
    return {name:[s.S.Zero]+L for name,L in v.items()}

def assemble(order=1,check=False):
    tag=('_test'if check else '')+f'_rows_{order}'
    rec=load(tag)
    wanted={display(k):(k,t)for k,t in sources(order)}
    if not check:assert set(wanted)==set(rec),sorted(set(wanted)-set(rec))
    for name,row in rec.items():
        assert row['input_sha256']==fingerprint(*wanted[name])
    result={};t0=time.monotonic()
    for kind in ('plain','reverse','tri','moving'):
        result.update(evaluate_block(kind,rec))
        print('evaluated',kind,len(result),round(time.monotonic()-t0,2),flush=True)
    sums=defaultdict(lambda:[s.S.Zero]*8)
    counts=Counter();groups={};terms=Counter()
    for name,item in sorted(rec.items()):
        idx,I,J,p,c=item['key']
        col=str(c)
        counts[c]+=item['source_rows']
        terms[c]+=1
        L=result.get(name,[s.S.Zero]*8)
        assert len(L)==8
        for j,v in enumerate(L):sums[col][j]+=v
        groups[name]=dict(key=item['key'],records=item['source_rows'],kind=item['kind'],b=dict(zip(powers,L)))
    vals={col:dict(zip(powers,map(s.expand,L)))for col,L in sorted(sums.items())}
    shifts={col:{p:s.expand((-1)**abs(p)*v)for p,v in L.items()}for col,L in vals.items()}
    extra=[(c,p)for c,L in vals.items()for p,v in L.items()if v.has(s.polylog,s.log)or v.free_symbols]
    out=dict(scope='Open bare RR, four-collinear ray only, K normalization before dividing by 16. b=-epsilon. I=(7,15^k), p=02,023,012.',
             order=order,angular_power=f'{order-1}+3*b',powers=powers,colors={c:colors[c]for c in counts},
             counts=counts,groups=terms,total_records=sum(counts.values()),b=vals,epsilon=shifts,
             spectrum_b={c:{p:v/16 for p,v in row.items()}for c,row in vals.items()},
             extra_constants=extra,by_group=groups)
    if check:
        primary=load(''if order==1 else f'_{order}')['by_group']
        for name,row in groups.items():
            assert all(not s.expand(v-s.sympify(primary[name]['b'][str(p)]))for p,v in row['b'].items()),name
        out['cross_checked']=list(groups)
    save(('_test'if check else '')+(''if order==1 else f'_{order}'),out)
    print('total',counts,'extra',extra,flush=True)
    return out

if __name__=='__main__':
    a=argparse.ArgumentParser()
    a.add_argument('--order',type=int,default=1)
    a.add_argument('--names',nargs='+')
    a.add_argument('--verbose',action='store_true')
    a.add_argument('--cross',action='store_true')
    a.add_argument('--assemble',action='store_true')
    opt=a.parse_args()
    if not opt.assemble:run(opt.order,opt.names,opt.verbose,opt.cross)
    if opt.assemble or not opt.names:assemble(opt.order,opt.cross)


