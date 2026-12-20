"""Independent angular representations on orthogonal and single-distance test families."""
from v20jtri_exact import *
def subtable():
    return {k:v for k,v in cases(4).items() if k[0] in ((13,15),(13,15,15))and k[1]==() and k[2] in ((),(13,))}
def candidate(table):
    V,P,R,A=setup()
    x=reduce_v(vtable(record(table)),V)
    mid=reduce_both(x,(R,A),first_only=True)
    end=reduce_both(x,(R,A))
    print('reduced',len(end),flush=True)
    rows=[[i,j,l,[str(v[k])for k in range(7)]]for (i,j,l),v in sorted(end.items())]
    rows.extend([i,3,j,v]for i,j,v in contact(mid,A))
    return contract(transport(A,boundary(V,P,R,A)),rows)
def direct():
    import v20jetF13_orth as O
    from v20jetF13 import ctx
    ctx.cap=12
    def src():
        for (I,p,J),rows in subtable().items():
            for j,X,D,z,idx in rows:yield (len(I),J),0,j,X,D,z
    ref=O.integrate(src)
    return {v[0][-1]:ref[len(I),J] for (I,p,J),v in subtable().items()}
def run():
    a=direct()
    print(a,flush=True)
    b=candidate(subtable())
    out={i:[s.expand(x-y)for x,y in zip(a[i],b[i])]for i in a}
    print('differences',out,flush=True)
    assert not any(any(v)for v in out.values())
    (results/'v20jtri_cross.json').write_text(json.dumps(dict(
       scope='FAf no negative D powers. Three independent orthogonal-subsystem checks, not added to D03,D13.',
       reference=a,differences=out),indent=1,default=str)+'\n',encoding='utf8')
if __name__=='__main__':run()
