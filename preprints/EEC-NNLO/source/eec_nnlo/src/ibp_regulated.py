"""Obtain the PP finite coefficient directly from separately divergent d-dimensional cuts."""
import json
import mpmath as mp
from ibp_de import integrate,OUT
from ibp_pp import pp


def cuts(z,eps):
    b=mp.mpf(2)/3
    r=2*(1-eps)/(3-2*eps)*mp.exp(mp.euler*eps)*mp.gamma(1-eps)/mp.gamma(2-2*eps)
    k=r*mp.pi*eps*mp.cot(mp.pi*eps)
    q0=integrate(3,z,eps)[0]
    q1=integrate(4,z,eps,eps)[0]
    q2=integrate(4,z,eps,2*eps)[0]
    return (b*q0-r*q1)/eps,(b*b*q0/eps**2,-2*b*r*q1/eps**2,r*k*q2/eps**2)


def main():
    mp.mp.dps=50
    rows={}
    for z in ('.05','.5','.9'):
        a,b,c=pp(z)
        history=[]
        for t in ('-.01','-.00001','-1e-10','-1e-11'):
            eps=mp.mpf(t)
            B,parts=cuts(z,eps)
            C=sum(parts)
            history.append(dict(eps=t,B=str(B),B_target=str(b),B_dev=str(abs(B-b)),
                    C_pieces=list(map(str,parts)),C=str(C),C_target=str(c),C_dev=str(abs(C-c))))
            print(z,t,mp.nstr(C,18),mp.nstr(abs(C-c),6),flush=True)
        C0=(10*mp.mpf(history[-1]['C'])-mp.mpf(history[-2]['C']))/9
        dev=abs(C0-c)
        assert dev<mp.mpf('1e-17')*(1+abs(c))
        rows[z]=dict(rows=history,first_order_extrapolate=str(C0),extrapolated_dev=str(dev))
    (OUT/'ibp_regulated.json').write_text(json.dumps({'dps':mp.mp.dps,'piece_order':['3-body UV','4-body UV','bubble interference'],'points':rows},indent=2)+'\n')


if __name__=='__main__':
    main()
