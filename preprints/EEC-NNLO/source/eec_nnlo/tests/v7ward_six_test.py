"""Exact total derivative certificate and the six unresolved PP diagrams."""
from v7ward_six import *
from v7ward_six import test as fixed_test
import sympy as sp

def test():
    s,l,x,y,P=sp.symbols('s l x y P')
    A=-P*s**2;B=s*((y-x)+(P-y+x)*s)
    C=(1-s)*(1-y*s)
    F=A*l**2+B*l+C
    D=(1-s)**2*((x-y)**2+4*P)+2*P*(2-x-y)*s*(1-s)+P**2*s**2
    assert sp.expand(B**2-4*A*C-s**2*D)==0
    v0=y-x;v1=P-v0
    L=s*D.diff(s)
    M=D-L/2
    N=((v0+s*v1)*D.diff(s)-2*v1*D)/(4*P)
    assert sp.expand(s*D*F.diff(s)-L*F-(M*l+N)*F.diff(l))==0
    assert sp.expand(D-((1-s)*(2-x-y)+P*s)**2+
                     4*((1-x)*(1-y)-P)*(1-s)**2)==0
    data=json.loads((ROOT/'results/v7ward_six.json').read_text())
    check=json.loads((ROOT/'results/v7ward_join.json').read_text())
    assert data['indices']==check['remaining']
    assert max(data['energy'][-1]['relative'].values())<2.e-8
    assert max(testrow['err'][key]for testrow in fixed_test()[-1:]
               for key in testrow['err'])<1.e-9
    print('v7ward six OK')
if __name__=='__main__':test()
