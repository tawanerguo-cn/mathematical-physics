"""Independent production after primary_local pilot, fixed coefficient +6 on F(0) error."""
from primary_local import *
def refine(i):
    return net(integrand,8,19,996641+i)
def run():
    ref=np.array(json.loads((ROOT/'results/primary_boundary.json').read_text())['reference'])
    with Pool(6) as pool:
        a=[]
        for x in pool.imap(refine,range(32)):
            a.append(x)
            if len(a)%8:continue
            y=np.array(a)
            out=dict(seed=996641,power=19,control_coefficient=6,ref=ref.tolist(),
             raw=stats(a),controlled=stats(y[:,3:]+6*(y[:,:3]-ref)))
            print(len(a),out['raw']['mean'],out['controlled']['mean'],out['controlled']['se'],flush=True)
            (ROOT/'results/primary_refine.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
if __name__=='__main__':run()
