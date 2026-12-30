"""Complete both J12 pieces and check J13 with alternate angular reduction."""
from v20jfull_linear import *
def reduced0(I,J,U,tag,show=False,sec_only=None):
    units={}
    for p,L in lower(U).items():
        k=(I,p,J)
        V=treeparts(k,0,L)[1]
        if show:print('forest',p,len(L),[(len(E),o)for D,E,o in V],flush=True)
        units[str(p)]=dict(order=[o for D,E,o in V],b=total(checked(D,E,o,show)for D,E,o in V))
    for sec in ((0,1) if J in ((3,),(12,),(5,))else(None,)):
        fn=results/('v20jfull_linear_'+tag+'_'+str(sec)+'.json')
        if fn.exists():
            units['cycle'+str(sec)]=json.loads(fn.read_text())
            continue
        S=Linear(I,J,sec);D,E=S.get(U)
        od=order0(D,S.active)
        if show:print('cycle',J,sec,len(E),od,flush=True)
        # The final J12 sector has many equivalent rational coefficients
        # in the last variable. Collect them before multiplying matrices.
        import v20jfull_late
        old=v20jfull_late.contract_scalar
        v20jfull_late.contract_scalar=(J==(12,) and sec==1 and tag=='12')
        try:b=checked(D,E,od,show)
        finally:v20jfull_late.contract_scalar=old
        h=dict(order=od,b=b)
        fn.write_text(json.dumps(h,indent=1)+'\n',encoding='utf8')
        units['cycle'+str(sec)]=h
    return dict(method='linear_angle',cuts=units,b=total(v['b']for v in units.values()))
def run_all(show=False):
    ctx.cap=15
    path=results/'v20jfull_cycle.json'
    table=json.loads(path.read_text(encoding='utf8'));db=tab()
    for J in ((13,),(12,13),(12,)):
        k=((15,),(1,2,4),J);tag=key0(0,k)
        U0=cases(0)[k]
        subs=subtables(k,U0)
        I,Q,U=subs[0]
        print('start',J,len(U),flush=True)
        m=reduced0(I,Q,U,'_'.join(map(str,J)),show)
        if J==(13,):
            checkeq(table[tag],m)
            (results/'v20jfull_linear_check.json').write_text(json.dumps(m,indent=1)+'\n',encoding='utf8')
            print('independent J13 PASS',flush=True)
            continue
        if len(subs)==2:
            n=reduced0(*subs[1],tag='difference',show=show)
            m['b']=total((m['b'],n['b']))
            m['difference']=n
        print('finished',tag,m['b'],flush=True)
        for c in (0,1,2):
            V=cases(c)[k]
            if c:
                m=linear(table,c,k,db)
                assert m is not None
            table[key0(c,k)]=dict(I=I,edges=k[1],J=J,id=V[0][-1],count=len(V),**m)
        path.write_text(json.dumps(table,indent=1)+'\n',encoding='utf8')
        gc.collect()
if __name__=='__main__':run_all(True)
