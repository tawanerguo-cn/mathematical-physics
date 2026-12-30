from v20cl_four import read4,compile4,value4,results
from v20cl_run import dump,circle,angles
import json
configs=[(22,'.016',100),(26,'.013',130)]

def main():
    T=read4();tab=compile4(T)
    lo,hi=[circle(tab,*cfg,which=angles,evaluate=value4)for cfg in configs]
    err={e:max(float(abs(v-u)/(1+abs(u))) for z,D in S.items()for c,L in D.items()for v,u in zip(lo[e][z][c],L))for e,S in hi.items()}
    data=dump(hi);total=data.pop('sum')
    print(err,total['0.5'],total['C_parameter'])
    obj=dict(scope='Born bare RR, 11/630 unpinched shapes, measured within 1+4 and one detector absent from internal denominators except pair 01. b=-epsilon.',records=sum(map(len,T.values())),configs=configs,powers=list(range(-6,1)),scaled=err,values=total,shapes=data)
    (results/'v20cl_four_answer.json').write_text(json.dumps(obj,indent=1)+'\n',encoding='utf8')
if __name__=='__main__':main()


