from v8six_quad import *
def check(ij,N,ep=m.mpf('-5.23')):
    name='%s_%s'%ij
    ref=json.load(open(ROOT/'results/v7ward_six.json'))['energy'][-1]['direct'][name]
    value=float(evaluate(ij,N,'.5',ep=ep)[0])
    return dict(name=name,h=float(1-ep),z=.5,N=N,value=value,reference=ref,rel=abs(value/ref-1))
if __name__=='__main__':
    out=[]
    for ij,N in [((2,3),10),((2,3),18),((0,4),10),((1,3),10),((1,5),10),((2,4),10),((1,4),6),((1,4),8)]:
        x=check(ij,N)
        print(x,flush=True)
        out.append(x)
        (ROOT/'results/v8six_verify.json').write_text(json.dumps(out,indent=2)+'\n')
