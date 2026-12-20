"""Next tensor projection for the complete RR color basis, at a selected D.
Finite J=2 only. This is not the UV/IR-finite answer.
"""
from cdr_project5 import *
def collect(D=4,J=2,families='iqsg'):
    t=time.time()
    h=F(D-2,2); a=Projection(D)
    mp.dps=75
    data=dict(D=D,J=J,units='Born denominator held at 4. No CDR multiplier norm. Finite geometric truncation of individual diagrams. NOT PHYSICAL.',groups={})
    path=ROOT/f'results/cdr_J{J}_D{D}.json'
    for fam in families:
        print(fam,'start',time.time()-t,flush=True)
        famdata={}
        for k,p in zip(labels[fam],make(fam,D,J),strict=True):
            print(fam,k,'monomials',len(p),time.time()-t,flush=True)
            s=sym(p)
            print(fam,k,'sym',len(s),time.time()-t,flush=True)
            r=a.reduce(s,0,1)
            tab=a.transform(10*r)
            inc=F(0)
            for (g,b,c,m),q in r.to_dict().items():
                for u in range(b+1):
                    inc+=q*(-1)**u*comb(b,u)*Bshift(2*h,g+b,3*h,c+m)*Bshift(2*h,g+c+u,2*h,m)*Bshift(h,g+u,h,0)
            print(fam,k,'rows',len(tab),'inc',inc,time.time()-t,flush=True)
            ang={z:mp.nstr(a.value(tab,z),28) for z in (ROOT/'data/nine_z.txt').read_text().split()}
            famdata[k]=dict(inc_unit_volume=str(inc),rows=dump(tab),angles=ang)
            data['groups'][fam]=famdata
            path.write_text(json.dumps(data,separators=(',',':'))+'\n')
    print('end',time.time()-t)
if __name__=='__main__':collect(*map(int,sys.argv[1:]))
