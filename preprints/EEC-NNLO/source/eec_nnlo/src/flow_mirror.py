"""Independent control using opposite daughter azimuths and an adapted mass map."""
from flow_production import *
def mirror(v,z,power=2,degree=3):
    v,j=shape(v)
    r=v[:,7];q=r**degree
    base,logs=local5(v,0.,z,power)
    x=local5(v,q,z,power)[0]
    v[:,6]=(v[:,6]+.5)%1
    y=local5(v,q,z,power)[0]
    delta=degree/r*((x+y)/2-base)
    comp=2*np.log(v[:,0])*base+logs
    return j[:,None]*np.column_stack([base,2*delta/3,2*comp/3,2*(delta+comp)/3])
def calc(arg):
    z,k,i,ex=arg
    return net(lambda v:mirror(v,z,2+i%2,2+int(i%4>=2)),8,ex,882011+100*k+i)
def main(ex=16,reps=24):
    ref=json.loads((ROOT/'results/primary_match.json').read_text())['points']
    out=dict(exponent=ex,replicates=reps,seed='882011+100*k+i',columns=['F0','difference','logarithm','R'],rows=[])
    start=time.time()
    with Pool(6) as pool:
        for k,z in enumerate([.01,.5,.1]):
            x=float(ref[str(z)]['F0'])
            a=[]
            for u in pool.imap(calc,[(z,k,i,ex) for i in range(reps)]):
                a.append(u)
                if len(a)%6:continue
                r=np.array(a);b=r[:,3]+6*(r[:,0]-x)
                st=stats(b)
                print(z,len(a),st['mean'],st['se'],stats(a)['se'][-1],time.time()-start,flush=True)
            d=dict(z=z,F0_ref=x,all=stats(a),cv6=stats(b),quadratic=stats(b[np.arange(reps)%4<2]),cubic=stats(b[np.arange(reps)%4>=2]))
            out['rows'].append(d)
            (ROOT/'results/flow_mirror.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
if __name__=='__main__':main()
