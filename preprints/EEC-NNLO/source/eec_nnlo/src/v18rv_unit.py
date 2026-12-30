from v18rv import *
def run():
 mp.dps=22
 vals=[]
 for j,l in [(1,0),(2,0),(3,1),(4,0),(5,5)]:
    for h in [mp.mpf('2.72'),mp.mpf('1.18')]:
        a=unit(h,j,l)
        err=None
        if 3*h-1>j:
            r=2*h+1+l;t=h+1+l
            q=mp.beta(r,4*h-1)*mp.beta(t,h+1)*mp.hyper([2*h+1+j,r,t],[6*h+l,r+1],1)
            err=float(abs(a/q-1));assert err<1e-9
        vals.append([j,l,str(h),str(a),err])
        print(vals[-1],flush=True)
 T,v=select('RVq','Fff')
 A=prepare(T,v)
 B=prepare(T,v[:-2]+[2*i for i in v[-2:]])
 b=mp.mpf('.21');u=mp.power(2,2*b)
 ans=(A(b)-u*B(b))/(1-u)
 print('continued local moment',ans,flush=True)
 (root/'results/v18rv_unit.json').write_text(json.dumps(dict(samples=vals,Fff_disconnected=str(ans)),indent=1)+'\n')
if __name__=='__main__':run()
