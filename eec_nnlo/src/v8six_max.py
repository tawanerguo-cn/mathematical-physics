from v8six_dual import *
def run():
    ij=(1,4)
    out=[]
    for N in [10,14,18,22]:
        t=time.monotonic()
        a=evaluate(ij,N,.5,pre=schwinger(ij,N,proj=True),evaluator='eval')
        rec=dict(N=N,z=.5,engine='eval',values=list(map(float,a)))
        print(rec,time.monotonic()-t,flush=True)
        out.append(rec)
        (ROOT/'results/v8six_max.json').write_text(json.dumps(dict(pair=ij,runs=out,order='eps^(1-len(values)) through finite, bare PP FAf'),indent=2)+'\n')
if __name__=='__main__':run()
