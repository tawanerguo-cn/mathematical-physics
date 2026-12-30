"""Validate and extract the Laurent table for 281."""
from v20pure281_outer import load,source281,data,simple_table,evaluate,ctx,C,root,build,fingerprint,recorded
from v20pure281_kz import full
from v20cl_run import circle,dump
from v20master_rr import evaluate as inclusive,collect
from time import monotonic
from collections import defaultdict
import json


def prepare(T):
    assert fingerprint(T)==recorded()['source']
    W,J=source281(T)
    # Verify the common colour direction before dropping the first two rows.
    for table in W,J:
        for poly in table.values():
            f=defaultdict(lambda:[0,0,0])
            for (m,o,c,al,s),q in poly.terms():f[m,o,al,s][int(c)]+=q
            assert all(a==2*c and b==-3*c for a,b,c in f.values())
    print('colour identity',len(W),len(J),flush=True)
    return simple_table(J)


def project(b,tab,angles,N):
    ctx.prec=480
    shift='1e-17' if N<190 else '1e-24'
    V=evaluate(1+b.mid(),tab,N,angles,shift=shift,reg=2*C(shift))
    return {(5,6,13,14,15,15):{z:{k[1]:v[z] for k,v in V.items()}for z in angles}}


def circles(S,configs):
    a,d=[circle((load(),S),*cfg,which=['0.5'],evaluate=project)for cfg in configs]
    err={e:max(float(abs(v-u)/(1+abs(v)))for z,D in U.items()for c,L in D.items()
               for v,u in zip(L,a[e][z][c]))for e,U in d.items()}
    vals=dump(d)
    print(err,vals['sum'],flush=True)
    return dict(settings=configs,shifts=['1e-17','1e-24'],reg='2*shift',scaled_shift=err,
                values=vals.pop('sum'),shapes=vals)


def checks(T,S):
    ctx.prec=480
    V=load(finite=True)
    b=C('.043')
    ref=inclusive(collect(T),b,140)
    out=[]
    for N,shift in ((136,'1e-12'),(192,'1e-20')):
        Y=full(b,N)
        w=evaluate(1+b,(V,S),N,('0.5','M1'),shift,finite=Y,reg=2*C(shift))
        rel={str(i)+'_'+c:float(abs(y['M1']/ref[i,c][1]-1))for (i,c),y in w.items()}
        print(N,rel,w[281,'FAA']['0.5'].str(23),flush=True)
        out.append(dict(N=N,shift=shift,M1_relative=rel))
    return out


def run():
    import sys
    build.mkdir(parents=True,exist_ok=True)
    T=data((281,))
    S=prepare(T)
    sh=build/'laurent.json'
    cr=build/'checks.json'
    if '--check' not in sys.argv:
        r=circles(S,((16,'.005',164),(20,'.003',206)))
        sh.write_text(json.dumps(r,indent=1)+'\n',encoding='utf8')
    if '--circles' not in sys.argv:
        w=checks(T,S)
        cr.write_text(json.dumps(w,indent=1)+'\n',encoding='utf8')
    if '--check' in sys.argv or '--circles' in sys.argv:return
    r=json.loads(sh.read_text(encoding='utf8'))
    w=json.loads(cr.read_text(encoding='utf8'))
    assert max(w[-1]['M1_relative'].values())<1e-10 and max(r['scaled_shift'].values())<1e-10
    obj=dict(scope='Bare RR 1+4, centre angle z=1/2, no other cuts.',ids=[281],masks=[T[0][1]],
             records=len(T[0][2]),b='-epsilon',powers=list(range(-6,1)),M1_checks_b043=w,**r)
    (root/'results/v20pure281.json').write_text(json.dumps(obj,indent=1)+'\n',encoding='utf8')


if __name__=='__main__':run()
