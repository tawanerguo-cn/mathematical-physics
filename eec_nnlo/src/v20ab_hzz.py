"""Longitudinal projection of the four-body interference about the K direction."""
import v20ab_hsym as hs
from v20ab_hsym import f,a,b,u,s,D,ctx
from pathlib import Path
import json
def avg_z(p):
    U,V,W,Y,H,N=ctx(4).gens()
    q=p.compose(1+N-U-H,V,U-N-V,Y,H-N-Y,N)
    d1=(a-u)*(a+b)-2*(1-b)*u
    d2=(b-u)*(a+b)-2*(1-a)*u
    M={(0,0):D,(1,0):D*(a-u)/2,(0,1):D*(b-u)/2,
       (2,0):(D*(a-u)**2+d1*d1)/4,(0,2):(D*(b-u)**2+d2*d2)/4,
       (1,1):(D*(a-u)*(b-u)+d1*d2)/4}
    return f.expand(sum(f.Rational(str(c))*a**int(i)*b**int(j)*u**int(k)*M[int(x),int(y)] for (i,x,_,y,j,k),c in q.terms()))/D

def restore_born_zz(out):
    # The fixed quark-form-factor conversion itself multiplies the polarized Born.
    # hs.calc() uses the isotropic 2/3 factor, which must also be replaced.
    from poly_v3 import terms
    longitudinal=sum(avg_z(p)/a**k.count(3)/b**k.count(6)/u for k,p in terms(4)[0].items())
    isotropic=2*((a*b-u)*(a**-2+b**-2)+2*(1+u)*s/(a*b))/3
    change=f.factor(longitudinal-isotropic)
    for k,c in [('1',16),('Ls',-3),('Lu',3)]:
        out[k]=f.factor(f.cancel(f.together(out[k]+c*change)))
        print('polarized',k,f.factor(f.denom(out[k])),flush=True)
    return out
def main():
    original=hs.avg
    try:
        hs.avg=avg_z
        out=restore_born_zz(hs.calc())
    finally:hs.avg=original
    (Path(__file__).resolve().parents[1]/'results/v20ab_hzz.json').write_text(json.dumps({k:str(v) for k,v in out.items()},indent=2)+'\n',encoding='utf-8')
if __name__=='__main__':main()
