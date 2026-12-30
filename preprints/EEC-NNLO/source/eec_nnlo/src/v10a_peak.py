from v10a import *
from v9a_density import density
from v9a import lib as old
from v9a_poles import combine,s,minimum
from v6ab_probe import inspect
def matrix(p):
    return np.array([[s(i,j) for i in p] for j in p],float)
def view(seed,idx):
    tag=(seed>=10400)*3
    point=draws(seed,16)[idx:idx+1]
    row=sample(point,16,tag)[0]
    def gather(lib):
        q=np.zeros((4,5,4),np.longdouble);w=np.zeros((4,2),np.longdouble)
        n=lib(16,tag).replay_legs(*[ct.c_void_p(z.ctypes.data)for z in [point,q,w]])
        return q[:n],w[:n]
    q,w=gather(lib)
    q0,w0=gather(old)
    from mpmath import mp
    with mp.workdps(65):ds=np.array([density(p,tag) for p in q])
    den=sum(ds)*len(draws(seed,16));weights=w[:,0]/den;before=w0[:,0]/den
    j=np.argmax(abs(weights));p=q[j];F=matrix(p)
    terms=inspect(5,10,p=p)[2][0,0,:91]/den
    ss=[]
    for i in (0,1):
        for k in (2,4):
            I,K=combine(p[i],p[k],p[3]);G=p[6-k]
            h=s(K,G);z=s(I,G)
            ss.append([i+1,k+1,float(h),float(z)])
    return dict(seed=seed,idx=idx,min=float(row[0]),pair=int(row[1]),value=float(row[6]/65536),verified=float(weights.sum()),before=float(before.sum()),
     spin=float(row[10]/65536),soft=float(row[9]/65536),weights=weights.astype(float).tolist(),mapped=ss,edges=F[np.triu_indices(5,1)].tolist(),hardest=[[int(i),float(terms[i])] for i in np.argsort(-abs(terms))[:7]])
def replay():
    out=[]
    for seed,index in [(9141,43164),(9137,0)][:1]:
        out.append(view(seed,index))
    for j in (0,3):
        rows=[json.loads(p.read_text()) for p in WORK.glob(f's10{1+j}*.json')]
        for key in ('corrected','old','soft','spin'):
            t=max(rows,key=lambda x:x[key][2])
            z=view(t['seed'],t[key][3]);z['selection']=key
            out.append(z)
    return out
if __name__=='__main__':
    out=replay()
    for o in out:print(o['seed'],o['idx'],o['min'],o['pair'],o['value'],o['verified'],o['before'],o['spin'],o['soft'],o['hardest'][:3])
    (ROOT/'results/v10a_peak.json').write_text(json.dumps(out,indent=1)+'\n')
