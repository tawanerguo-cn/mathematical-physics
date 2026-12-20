from v8six_quad import *
def run(ij=(2,3)):
    zs=['0.5','0.25','0.75','0.1','0.9','0.05','0.95','0.01','0.99']
    data={}
    name='%s_%s'%ij
    logs=[]
    for N,power in ((14,1),(20,1),(22,2),(28,2)):
        pre=prepare(ij,N,power=power)
        for z in zs:
            if N==28 and z not in ('0.01','0.99','0.95','0.05'):continue
            if power==2 and z not in ('0.01','0.99','0.95','0.05','0.1','0.9','0.5'):continue
            t=time.monotonic()
            vals=list(map(float,evaluate(ij,N,z,pre=pre)))
            rec=dict(N=N,power=power,z=z,values=vals)
            print(rec,round(time.monotonic()-t,3),flush=True)
            logs.append(rec)
            (ROOT/'results'/('v8six_'+name+'.json')).write_text(json.dumps(dict(pair=ij,variable='epsilon',order='from 1/eps^3 through eps^0, bare PP FAf, Born, CDR, single interference including factor 2',runs=logs),indent=2)+'\n')
if __name__=='__main__':run()
