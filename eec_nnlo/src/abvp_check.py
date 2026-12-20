"""Direct, unexpanded checks for the Abelian vacuum polarization PP projection."""
import json
import mpmath as mp
from abvp import OUT, ratios, pp
from ibp_de import direct_four,direct_three

def cut_sum(z,e,L=0):
    e=mp.mpf(e)
    L=mp.mpf(L)
    rho,v,r=ratios(e)
    A=direct_three(z,e)[0]
    X=direct_four(z,e,2*e)
    fact=-mp.exp(3*L*e)*rho*X/(2*e)
    return mp.exp(L*e)*A/(2*e),fact*v,fact*r

def dispersion(x):
    x=mp.mpf(x)
    plus=mp.quad(lambda u:-1/(x+u),[0,1])
    tail=mp.quad(lambda u:x/(u*(x+u)),[1,mp.inf])
    # Vector correlator, from BCK (2009) eq. (15), before Abelian color stripping.
    Pi=(mp.mpf(55)/3-16*mp.zeta(3)-4*mp.log(x))/4
    calc=plus+tail+4*mp.zeta(3)-mp.mpf(55)/12
    return dict(stieltjes=calc,negative_Pi=-Pi,absolute_deviation=abs(calc+Pi))

def main():
    mp.mp.dps=54
    values={}
    for z,L in (('.05','0'),('.5','0'),('.9','0'),('.5','1.2')):
        target=pp(z,L)
        entries=[]
        for t in ('-0.01','-1e-9','-1e-10'):
            parts=cut_sum(z,t,L)
            value=sum(parts)
            entries.append(dict(eps=t,cuts=list(map(str,parts)),sum=str(value),error=str(abs(value-target))))
            print(z,L,t,mp.nstr(value,18),mp.nstr(abs(value-target),6),flush=True)
        estimate=(10*mp.mpf(entries[-1]['sum'])-mp.mpf(entries[-2]['sum']))/9
        err=abs(estimate-target)
        assert err<mp.mpf('1e-15')*(1+abs(target))
        values[z+','+L]=dict(target=str(target),history=entries,extrapolation=str(estimate),abs_dev=str(err))
    checks={x:dispersion(x) for x in ('.1','1','7')}
    assert all(t['absolute_deviation']<mp.mpf('1e-48') for t in checks.values())
    (OUT/'abvp_check.json').write_text(json.dumps({'dps':mp.mp.dps,'cuts':['VV_tree_CT','RV','RR'],
        'key':'z,L=ln(mu^2/Q^2)','PP':values,'dispersion':checks},default=str,indent=2)+'\n')

if __name__=='__main__':
    main()
