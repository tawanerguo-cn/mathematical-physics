"""Fast alternative checks on the five shape moments. No angular discretization error."""
from v20sing_rrcircle import *
from v20sing_rrmom5 import qangle,terms,ctx,arb

def moment(z,k,n=40,memo=None):
    st=time.perf_counter()
    z=qangle(z);Q=np.zeros(3)
    count=0;weight_error=0.;largest=0.;guarded=0
    if memo is None:memo={}
    with ctx.workdps(72):
        for p,w,cap in terms(z,k):
            count+=1
            if cap<1:guarded+=1
            if not cap:continue
            key=z,*p,n
            if key not in memo:
                try:memo[key]=projected((z,*p),n)
                except ArithmeticError:memo[key]=projected((z,*p),n,.21345)
            val,err=memo[key]
            Q+=float(w*cap)*val
            largest=max(largest,float(max(abs(val))))
            weight_error=max(err,weight_error)
        row=dict(z=str(z),level=k,n=n,count=count,guarded=guarded,
                 values=Q.tolist(),total=float(sum(Q)),max_abs=largest,
                 max_weight_error=weight_error,seconds=time.perf_counter()-st)
        name='v20sing_rrmom5_'+str(z).replace('/','_')+'.json'
        if (ROOT/'results'/name).exists():
            for r in json.loads((ROOT/'results'/name).read_text(encoding='utf-8'))['rows']:
                if r['level']==k:
                    ref=[float(arb(r['values'][t]).mid())for t in CHANNELS]
                    row['vs_abel']=float(max(abs(Q-ref)))
        print(row,flush=True)
        return row
if __name__=='__main__':
    out=dict(scope='Finite shape blocks from the exact 18-node angular projection. The positive radial rule is finite. Outer truncation errors excluded.',rows=[])
    for z,nc in [('1/2',3),('37/100',2),('3/4',2)]:
        memo={}
        for k in range(nc+1):
            out['rows'].append(moment(z,k,40,memo))
            (ROOT/'results/v20sing_rrcircle_mom.json').write_text(json.dumps(out,indent=1)+'\n',encoding='utf-8')
