"""Symbolic comparison of the maximal cuts with the two older N=0 tables."""
from v20endFAcollect import alpha_poly,j7_poly,poly,B
from v20rfamix_master import sy,b,reg,colors,coefficients,ROOT,json
from v20rfamix_lift import jplans
from v20rfamix_merge import descendants,add

def check():
    data={}
    for c in colors:
        a=coefficients(0,c)
        j=coefficients(1,c,reg)
        v=-b*poly(j7_poly(c))/(4+7*b)if c!=4 else sy.S.Zero
        delta={'N0 S':a['Istar']-poly(alpha_poly(c))/B}
        for i,k in enumerate(('U','Z')):
            delta['N0 '+k]=a[k]-v
            old=sy.sympify(jplans()[str((c,i))][3])if c in (0,1)else sy.S.Zero
            delta['N1 '+k]=j[k]-old
        delta={k:sy.cancel(x)for k,x in delta.items()}
        assert not any(delta.values()),(c,delta)
        d=descendants(c)
        assert len(d)==9
        data[c]=dict(delta=delta,low=add(*d.values()))
        print(c,delta,flush=True)
    (ROOT/'results'/'v20rfamix_cert_expr.json').write_text(json.dumps(data,indent=1,default=str)+'\n',encoding='utf8')
if __name__=='__main__':check()
