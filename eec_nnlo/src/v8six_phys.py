from v8six_dual import *
def run(ij):
    name='%s_%s'%ij
    zs=['0.5','0.25','0.75','0.1','0.9','0.05','0.95','0.01','0.99']
    logs=[]
    if ij in [(0,4),(1,5)]:
        conf=[(16,zs,'eval'),(24,zs,'eval'),(36,zs[-4:],'eval')]
    elif ij in [(1,3),(2,4)]:
        conf=[(12,zs,'fast'),(18,zs,'fast'),(24,zs[:1],'fast')]
    elif ij==(1,4):conf=[(8,zs[:1],'eval'),(12,zs[:1],'eval'),(16,zs[:1],'eval')]
    for N,Z,engine in conf:
        pre=schwinger(ij,N)
        for z in Z:
            t=time.monotonic()
            vals=list(map(float,evaluate(ij,N,z,pre=pre,evaluator=engine)))
            rec=dict(N=N,z=z,engine=engine,values=vals)
            print(rec,round(time.monotonic()-t,3),flush=True)
            logs.append(rec)
            (ROOT/'results'/('v8six_dual_'+name+'.json')).write_text(json.dumps(dict(pair=ij,variable='epsilon',order='from eps^(1-length) through eps^0, bare PP FAf, Born, CDR, single interference including factor 2. Diagnostic quadratures, stability not guaranteed.',runs=logs),indent=2)+'\n')
if __name__=='__main__':run(tuple(map(int,sys.argv[1])))
