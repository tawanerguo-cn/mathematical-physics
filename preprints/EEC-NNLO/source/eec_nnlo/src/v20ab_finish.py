"""The finite all-angle sample used in the FFf report."""
from v20ab_reangle import *
from v20ab_endangles import run as endpoint
from v20ab_pureangles import run as runpure
from v20ab_psangles import run as runps
def sslift(z):
    dest=correction(z,'ss',2)
    if dest.exists():return read(dest)
    base=read(ssfile(z,0))['charts']
    for r in read(correction(z,'ss',1))['charts']:base[r['i']+14*r['high']]=r
    threshold={.01:1e-5,.05:1e-5,.1:1e-5,.25:2e-7,.75:2e-7}.get(z,1.e-5)
    rows=[];st=time.time()
    for v in base:
        hi=v['high'];j=v['i']
        if max(abs(x) for x in v['tail'])<threshold and not (hi and j in (6,7,20)):continue
        b,e=list(charts(hi))[j]
        sc=[];n=[]
        for k,m in enumerate(e['M']):
            a=1.24
            nn=17
            if (m[1] or m[3]) and not m[0]:
                a=min(20.,1.34/math.sqrt(z));nn=21+round(-1.6*math.log(z))
            if hi and j in (6,7,20) and m[3] and not m[0]:
                nn+=8;a*=1.15
            if b[0] and z<.1 and m[2]:nn+=3
            sc.append(a);n.append(nn)
        a,d=evaluate(b,e,n,sc,hi,(4,1),cut=4,z=z)
        rows.append(dict(high=hi,i=j,n=n,sc=sc,value=a/2,tail=[x/2 for x in d]))
    out=dict(charts=rows,seconds=time.time()-st)
    dest.write_text(json.dumps(out,separators=(',',':'),allow_nan=False)+'\n',encoding='utf-8')
    print(z,'SS2',len(rows),out['seconds'],flush=True)
    return out
targets={.25:(1.5e-6,1e-5,4e-7),.75:(1.5e-6,1e-5,4e-7),.01:(.001,.003,.0001),.99:(.001,.006,.00001),
         .1:(.00004,.0001,1.e-5),.9:(.00005,.0002,1.e-6),.05:(.0002,.0005,2.e-5),.95:(.0002,.0008,2.e-6)}
def initial(z):
    if z in (.01,.99):endpoint(z)
    else:
        runpure(z);runps(z)
        for i in (1,2):
            if not ppad.path(z,i).exists():ppad.run(z,i)
    r,g,b=targets[z]
    rerun(z,1,r,g);ss(z,b)
second={.01:(.00035,.0008),.99:(.0015,.003),.05:(.00006,.00018),.95:(.0001,.0004),
        .1:(.00001,.000025),.9:(.000025,.00012),.25:(None,4e-6),.75:(None,4e-6)}
def final(z):
    initial(z)
    r,g=second[z]
    rerun(z,2,r,g)
    if z<=.25:sslift(z)
    if z in (.95,.99) and not correction(z,'psr',3).exists():
        from v20ab_endpoint_tiles import solve as tiled
        tiled(z)
    v=combo(z,3)
    print('final',z,v['FFf'],v['pole_error'],v['PS_embedded_abs_sum'],v['SS_embedded_abs_sum'],flush=True)
    return v
def summary():
    out=[]
    for z in sorted([.5,*targets]):
        v=combo(z,3)
        v['old_fixed_mass']=known(z)['FFf_reassembled']
        if z!=.5:
            p=combo(z,1);v['prior_map']=p['FFf'];v['difference']=v['FFf']-p['FFf']
            if z in (.95,.99):
                fail=combo(z,2)
                v['underresolved_stage2']=dict(FFf=fail['FFf'],pole_error=fail['pole_error'])
                v['uses_full_axis_tiles']=correction(z,'psr',3).exists()
        else:
            p=read(RES/'v20ab_half.json');v['prior_map']=p['FFf_alt'];v['difference']=p['alt_difference']
        print(z,v['FFf'],max(abs(x) for x in v['pole_error']),v['difference'],flush=True)
        out.append(v)
    (RES/'v20ab_nine.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n',encoding='utf-8')
    return out
if __name__=='__main__':
    for arg in sys.argv[1:]:
        if arg=='summary':summary()
        else:final(float(arg))
