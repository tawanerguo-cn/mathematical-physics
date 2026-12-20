"""Reduce the paired RR measurement vectors. Never combine different cutoffs."""
from pathlib import Path
import json,csv,sys
import numpy as np
root=Path(__file__).resolve().parents[1]
Z=[.01,.05,.1,.25,.5,.75,.9,.95,.99]
H=[.6,1.,1.4]
def read(path):
    raw=[json.loads(t) for t in path.read_text().splitlines()]
    assert len(set(x['seed'] for x in raw))==len(raw)
    c=raw[0]['cuts']
    assert all(x['cuts']==c and x['power']==raw[0]['power'] and x['mode']==raw[0]['mode'] for x in raw)
    vec=np.array([x['avg'] for x in raw])
    return raw,c,vec[:,:-1].reshape(len(raw),len(c),32),vec[:,-1]
def save(file,rows):
    with (root/'results'/file).open('w') as f:
        w=csv.DictWriter(f,list(rows[0].keys()))
        w.writeheader();w.writerows(rows)
def se(v):
    return v.std(0,ddof=1)/np.sqrt(len(v))
def reduce(raw,c,mat,vol):
    ref=list(csv.DictReader((root/'results/nsref_layers.csv').open()))
    ref=[row for row in ref if row['layer']=='4' and row['mode']=='moms']
    assert [int(x['index']) for x in ref]==list(range(5))
    peak=np.array([x['peak'][:-1] for x in raw]).reshape(mat.shape)
    y=[];mom=[]
    for i,cut in enumerate(c):
        for k in range(32):
            v=mat[:,i,k]
            diff=mat[:,i,k]-mat[:,c.index(1e-6),k]
            row=dict(D=v.mean(),SE=se(v),nrep=len(v),power=raw[0]['power'],
                     delta_1em6=diff.mean(),SE_delta_1em6=se(diff),
                     max_point_abs=peak[:,i,k].max()/len(v),
                     max_loo_abs=np.max(abs(v-v.mean()))/(len(v)-1))
            if k>=27:
                R=ref[k-27];b=float(R['RR'])/40;err=float(R['RR_err'])/40
                mom.append(dict(cut=cut,k=k-27,**row,stock=b,stock_SE=err,
                                abs_diff_stock=abs(v.mean()-b)))
            else:
                other=mat[:,i,9+k%9];d=v-other
                y.append(dict(cut=cut,h=H[k//9],z=Z[k%9],**row,delta_h1=d.mean(),SE_delta_h1=se(d)))
    save('v5d5.csv',y);save('v5d5_mom.csv',mom)
    print('volume and SE',vol.mean(),se(vol),'target',1/144)
    print('replicates',len(raw))
    for i,cut in enumerate(c):
        print('cut',cut,'h=1',mat[:,i,9:18].mean(0).round(4),se(mat[:,i,9:18]).round(4))
        print('mom',mat[:,i,27:].mean(0).round(4),se(mat[:,i,27:]).round(4))
def paired_gate(raw,c,mat,vol):
    alt,c2,arr,_=read(root/'data/v5d5_gate.jsonl')
    assert c2==c and len(alt)==len(raw)
    assert all(b['mode']==2 and a['mode']==3 and (b['seed'],b['power'])==(a['seed'],a['power'])
               for a,b in zip(raw,alt))
    ref=mat
    diff=ref-arr
    rows=[]
    for i,cut in enumerate(c):
        for k in range(32):
            v=diff[:,i,k];va=ref[:,i,k];vb=arr[:,i,k]
            rows.append(dict(cut=cut,h=H[k//9] if k<27 else '',z=Z[k%9] if k<27 else '',
                        k=k-27 if k>=27 else '',nrep=len(alt),power=alt[0]['power'],D_half=va.mean(),
                        SE_half=se(va),D_one=vb.mean(),SE_one=se(vb),delta=v.mean(),SE_delta=se(v)))
    save('v5d5_gate.csv',rows)
    for i,cut in enumerate(c):
        print(cut,'half minus one, h=1 z=.5 and M0',diff[:,i,[13,27]].mean(0),se(diff[:,i,[13,27]]))
def narrow():
    base,c,B,V=read(root/'data/v5d5_gate.jsonl')
    raw,c1,A,V1=read(root/'data/v5d5_delta.jsonl')
    assert c==c1 and len(base)==len(raw)
    assert all(x['mode']==2 and y['mode']==4 and (x['seed'],x['power'])==(y['seed'],y['power'])
               for x,y in zip(base,raw))
    np.testing.assert_allclose(V,V1,rtol=1e-10)
    X=A+B
    rows=[]
    for i,cut in enumerate(c):
        for k in range(32):
            v=X[:,i,k]; dv=A[:,i,k]; dd=v-X[:,c.index(1e-6),k]
            rows.append(dict(cut=cut,h=H[k//9] if k<27 else '',z=Z[k%9] if k<27 else '',
                        k=k-27 if k>=27 else '',nrep=len(base),power=base[0]['power'],D=v.mean(),
                        SE=se(v),delta_1em6=dd.mean(),SE_delta_1em6=se(dd),delta_uv=dv.mean(),
                        SE_delta_uv=se(dv),max_loo_abs=np.max(abs(v-v.mean()))/(len(v)-1)))
    save('v5d5_narrow.csv',rows)
    for i,cut in enumerate(c):
        print(cut,'narrow h=1 z=.5 and M0',X[:,i,[13,27]].mean(0),se(X[:,i,[13,27]]))
    return base,c,X,V
def shell():
    base,c,X,V=narrow()
    raw,cc,S,V2=read(root/'data/v5d5_shell.jsonl')
    assert cc==[1e-8] and len(base)==len(raw)
    assert all(y['mode']==6 and (x['seed'],x['power'])==(y['seed'],y['power']) for x,y in zip(base,raw))
    np.testing.assert_allclose(V,V2,rtol=1e-10)
    D=X[:,c.index(1e-7),:]+S[:,0,:]
    rows=[]
    for k in range(32):
        v=D[:,k];dd=S[:,0,k]
        rows.append(dict(cut=1e-8,h=H[k//9] if k<27 else '',z=Z[k%9] if k<27 else '',
                   k=k-27 if k>=27 else '',nrep=len(base),power=base[0]['power'],D=v.mean(),
                   SE=se(v),delta_1em7=dd.mean(),SE_delta_1em7=se(dd),
                   max_loo_abs=np.max(abs(v-v.mean()))/(len(v)-1),
                   shell_peak=max(x['peak'][k] for x in raw)/len(raw)))
    save('v5d5_shell.csv',rows)
    print('narrow 1e-8 h=1 z=.5 and M0',D[:,[13,27]].mean(0),se(D[:,[13,27]]))
if __name__=='__main__':
    data=read(root/'data/v5d5.jsonl')
    assert data[0][0]['mode']==3
    reduce(*data)
    if 'gate' in sys.argv:paired_gate(*data)
    if 'shell' in sys.argv:shell()
    elif 'narrow' in sys.argv:narrow()
