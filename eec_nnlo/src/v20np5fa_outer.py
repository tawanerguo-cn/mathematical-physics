"""Back-to-back applications of the ordered LC integral."""
from v20np5fa_kernels import save,load,root
from v20np5fa_summary import scale,diagonal,stats
from v20np5fa_bulk import angular,modes,scan
from v20pure import read
import numpy as np,sys
def exists(key):return (root/('results/v20np5fa_'+key+'.json')).exists()
def deterministic(z,n,m=3,az=-1):
    import v20np5fa_faces as a,v20np5fa_counter as c,v20np5fa_four as f,v20np5fa_pair as p
    k='%s_%d_%d_%d'%(z,n,m,az)
    if not exists('mobfaces_'+str(z)):a.coefficients(z,True)
    if not exists('four_'+k):f.run(z,n,m,az)
    if not exists('counter_'+k):c.run(z,n,m,az)
    if not exists('pair_'+k+'_4'):p.run(z,n,m,az,4)
    u=angular(z,n,4,n,m,az)
    print('combined',z,n,m,az,u,'shifted',[(d,float(u@scale(d)))for d in [12,18,24]],flush=True)
    return u
def pilot(z,n,seed,reps,tag='outer',ngrid=22,power=2.5,beta=(1,3,3),m=3,az=-1,extra=0):
    return scan(z,n,seed,reps,tag=tag,nang=ngrid,ncounter=ngrid,m=m,az=az,power=power,beta=beta,
                mode=tuple(i+8192+extra for i in modes()))


def source(z):
    key=str(z)
    hs='v20nine_pair'
    h4=read(hs)['h4'][key]
    fsrc='v20nine_FFF'if (root/'results/v20nine_FFF.json').exists()else 'v20ninepure_progress'
    f=read(fsrc)['points'][key]
    a=read('v20mixnine')['points'][key]
    idname='v20ninepure_'+key+'_x_140_16_8_49077_24'
    eid=read(idname)
    w=np.array(eid['local'])[:,-1,:]
    assert np.max(abs(w@[1,2,4]))<1e-5
    E=np.array(eid['total_means'][-1])
    assert abs(E@[1,2,4])<1e-5
    cov=np.cov(w.T)/len(w)
    f3=f['H5_3g'];a3=a['H5_3g']
    fse=f['real_levels'][-1]['GG_stderr']
    ase=a['scramble_se']['no_exchange'][4]
    var=np.sqrt((fse/4)**2+(ase/2)**2+cov[2,2])
    return dict(H3=float(read('v20hard')['points'][key]['total'][2]),H4=h4['H4'][2],H4_source=hs,H4_level=h4['best'],
                H4_absolute_cell_changes=h4['last_cell_change_sum'][2],H4_absolute_face_changes=h4['face_change_sum'][2],
                H5_FFF=float(f3+E[0]),H5_FFA=float(a3+E[1]),FFF_source=fsrc,FFA_source='v20mixnine',
                FFF_3g=f3,FFA_3g=a3,exchange_baseline=E.tolist(),
                FF_exchange_source=idname,exchange_covariance=cov.tolist(),FFF_3g_se=fse,FFA_3g_se=ase,
                subtracted=float((f3+2*a3)/4-E[2]),other_se=float(var))
def result(z,blocks,new,old,shift=18,m=3,az=-1):
    I=source(z)
    d=diagonal(z,blocks,shift=shift,ncounter=new,nface=new,prevface=old,prevcounter=old,m=m,az=az)
    H5=d['LC_H5']/4-I['subtracted'];raw=d['LC_raw']/4-I['subtracted']
    total=H5+I['H3']+I['H4']
    sem=float(np.hypot(d['LC_se']/4,I['other_se']))
    return dict(z=z,H5=H5,total=total,sem=sem,H5_raw=raw,total_raw=raw+I['H3']+I['H4'],
                sem_raw=float(np.hypot(d['LC_raw_se']/4,I['other_se'])),**I,**d)
if __name__=='__main__':
    for arg in sys.argv[1:]:
        z,*opts=arg.split(',')
        deterministic(float(z),*map(int,opts))



def covariance(rows):
    order=list(rows)
    fsrc=rows[order[0]]['FFF_source']
    f=read(fsrc)['points']
    mix=read('v20mixnine')
    A=mix['side_covariance_H5_3g']
    va=[A['order'].index(z) for z in order]
    C_ffa=np.sum(list(A['parts'].values()),axis=0)[np.ix_(va,va)]
    ev=[[z,c]for z in order for c in ['FFF','FFA','FAA']]
    e0=[read(rows[z]['FF_exchange_source'])for z in order]
    assert all(h['seeds']==e0[0]['seeds'] for h in e0)
    emat=np.concatenate([np.array(h['local'])[:,-1,:]for h in e0],axis=1)
    CE=np.cov(emat.T)/len(emat)
    def C(vals):return np.atleast_2d(np.cov(vals,ddof=1))/len(vals[0])
    def seq(z):
        return [k for tag,n,i,count in rows[z]['blocks']for k in range(i,i+count)]
    def gg(z):return f[str(z)]['GG_replicas']
    assert all(seq(z)==seq(order[0])and gg(z)['seeds']==gg(order[0])['seeds']for z in order)
    C_fff=C([gg(z)['values']for z in order])
    LC=np.array([np.array(rows[z]['replicas'])@scale(rows[z]['scale'])for z in order])
    C_d=C(LC)
    CT=CE.copy()
    for mat,col in [(C_fff,[1,0,-.25]),(C_ffa,[0,1,-.5]),(C_d,[0,0,.25])]:
        CT+=np.kron(mat,np.outer(col,col))
    T=np.kron(np.eye(len(order)),np.array([[1,2,4]]))
    assert np.allclose(T@CT@T.T,C_d,rtol=1e-9,atol=1e-6)
    assert np.allclose(np.diag(CT)[2::3],[rows[z]['sem']**2 for z in order],rtol=1e-8)
    return dict(order=ev,angles=order,LC_seeds=seq(order[0]),LC=C_d.tolist(),FFF_3g=C_fff.tolist(),FFA_3g=C_ffa.tolist(),
                exchange=CE.tolist(),H5=CT.tolist())
def combine(spec,label='outer'):
    rows={z:result(z,*args)for z,args in spec.items()}
    for z,q in rows.items():
        print('outer LC FAA',z,[(k,round(q[k],4))for k in ('LC_H5','LC_se','H5','total','sem','total_raw','sem_raw')],flush=True)
    ans={'scope':'Born dz at a_s^3. LC and FAA, non-singlet only. Shared exchange counted once.',
         'warning':'Randomized point-set errors only. Grid changes and unresolved tails are not included. LC_H5 contains no exchange. Reported individual colours use the original exchange baseline. Incorporate any v20cmex correction exactly once when combining the colours.',
         'covariance':covariance(rows),**{str(z):q for z,q in rows.items()}}
    save(label,ans)
    return ans



def transported(z,n,seed,count,*,maps=None,tag='outermain',ngrid=30,mode=(15569,15571,15571),beta=(1,3,3)):
    return scan(z,n,seed,count,tag=tag,nang=ngrid,ncounter=ngrid,m=3,az=-1,
                mode=mode,power=2.5,beta=beta,maps=maps)

