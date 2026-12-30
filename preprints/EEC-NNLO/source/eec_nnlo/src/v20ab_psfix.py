"""Cancel the apparent cubic radial pole in the gluon detector J21 exactly."""
from v20ab_pstables import *
def make():
    p=psbase('gp')
    mu=u+(B+(1-x)*A)/2
    dD=u*(B+u+(1-x)*H)
    cs=dD+x*A*mu+x*S*(u+(1-x)*A)/2
    v=p['const']+p['J3241']*mu/(cs*dD)
    print('rational',len(v.n),len(v.d),flush=True)
    poly,count,Q=first('gp',{'ct':v})['ct']
    out,d=second(poly)
    for a,b in d.items():count[a]=count.get(a,0)+b
    print('=>',len(out),out.degrees(),count,flush=True)
    data=dict(Q=Q,den=count,p=[[*map(int,v),int(c)] for v,c in out.terms()])
    (DEST/'gpct.json').write_text(json.dumps(data,separators=(',',':')),encoding='utf-8')
    table('gpct')
if __name__=='__main__':make()
