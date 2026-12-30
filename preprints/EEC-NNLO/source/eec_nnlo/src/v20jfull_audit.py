"""Audit the original groups and exact identities of the full-mass result."""
from v20jfull_energy import *
def read(name):return json.loads((results/('v20jfull_'+name+'.json')).read_text(encoding='utf8'))
def paths_for(k,c,r):
    I,p,J=k;U=cases(c)[k]
    if 'forest'in r:
        assert r['method']=='Star'
        for q,order in zip(sectors(p),r['forest'],strict=True):
            R=Star(*k,q);D,E=R.lean(R.expression(c,U))
            yield D,E,order
    elif r['method']=='ray':
        order=tuple(r['order'])
        D={q:exact(v)for q,v in initial(*k).items()}
        E=Set(D).input(*k,order,c)
        yield D,E,order
    elif r['method']=='orbit' or r['method']=='linear':return
    elif len(p)==2 and 'parts'in r:
        mode,units=treeparts(k,c,U)
        assert mode==r['method']
        for (D,E,order),x in zip(units,r['order'],strict=True):
            assert list(order)==x
            yield D,E,order
    elif len(p)==2 or r['method'].startswith('mix'):
        D,E,m,order=plan(k,c)
        assert m==r['method']
        yield D,E,r['order']
    elif r['method']=='transfer_ratio':yield from cuts(k,c,U)
    elif r['method']=='precision_simplex':
        for (D,E),order in zip(pieces(k,c,U),r['order'],strict=True):yield D,E,order
    elif r['method']=='transfer':
        D,E,m,od=plan(k,c)
        yield D,E,r['order'][0]
    else:raise ValueError(k)
def check_low():
    out={**read('base'),**read('signed'),**read('tri2')}
    db=tab();log={};fail=[]
    for tag,t in out.items():
        c,I,p,J=ast.literal_eval(tag);k=I,p,J
        assert t['count']==len(db[c,k])
        if t['method']=='linear':
            q=linear(out,c,k,db)
            assert q=={h:t[h]for h in q}
        elif t['method']=='orbit':
            d,*z=ast.literal_eval(t['orbit']);h=tuple(z)
            a,v,f=signature(k,db[c,k]);b,w,g=signature(h,db[d,h])
            assert a==b and str(v/w)==t['ratio']
            checkeq(t,{'b':{j:str(sy.Rational(t['ratio'])*sy.sympify(u))for j,u in out[t['orbit']]['b'].items()}})
        rows=[]
        for D,E,order in paths_for(k,c,t):
            V=audit(D,E,list(order),False)
            bad=[z for z in V if not z[1]and z[2]<=0]
            if bad:fail.append((tag,bad))
            rows.append(dict(rays=len(V),order=order,unregulated=bad))
        log[tag]=rows
    return dict(groups=len(log),rows=sum(t['count']for t in out.values()),integrals=sum(map(len,log.values())),warnings=fail,records=log)
def check_alternatives():
    out=read('tri2');base0=read('base');tagged={}
    for k in [((15,),(0,1,3),(5,)),((15,),(0,2,3),(5,))]:
        t=out[key0(0,k)]
        v=simplex_solve(k,0)
        checkeq({'b':v},t)
        tagged[key0(0,k)]='unscaled triangle and precision simplex'
    for k in [((15,),(0,),(5,)),((15,15),(),())]:
        t=base0[key0(0,k)]
        v=calc(k,0,compact=True)
        checkeq({'b':v},t)
        tagged[key0(0,k)]='star and unscaled determinant'
    return tagged
def check_face():
    out=read('cycle')
    log={}
    for k in [((15,),(1,2,4),(13,)),((15,15),(1,2,4),())]:
        row=out[key0(0,k)]
        for key,S,D,E in plans(k,cases(0)[k]):
            t=row['parts'][str(key)]
            H,F=residue(S,D,E,shift='x')
            alt=push(H,F,tuple(t['face']),compact=True,face=1)
            checkeq({'b':alt},{'b':t['correction']})
            log[key0(0,k)]=dict(shift='x0/x1',exact=True)
    return log
if __name__=='__main__':
    ctx.cap=15
    info=check_low()
    path=results/'v20jfull_audit.json'
    path.write_text(json.dumps(info,indent=1)+'\n',encoding='utf8')
    print('audit',info['groups'],info['rows'],info['integrals'],info['warnings'][:3],flush=True)
    info['cross']=check_alternatives()
    path.write_text(json.dumps(info,indent=1)+'\n',encoding='utf8')
    print('compared',len(info['cross']),flush=True)
    info['analytic_regulator']=check_face()
    path.write_text(json.dumps(info,indent=1)+'\n',encoding='utf8')
    assert not info['warnings']
    print('PASS',flush=True)
