"""Assemble RR m=3, j=1 at LP and NLP, with a check on the leading Mellin coefficients."""
from v20rfseven_guard import install
if __name__=='__main__':install(850)
from v20input import results,colors
from hashlib import sha256
import sympy as s
import json
SOURCES=('backgap01','backgap01_log','backrrone_01','backrrone_02','backrrone_03','backgap12','backrrone_delta')
def read(tag):
    return json.loads((results/f'v20{tag}.json').read_text('utf8'))
def coeff(row,j):
    return s.sympify(row[str(j)])if -4<=j<=0 else s.S.Zero
def f(K,j):
    return K[j+4]if -4<=j<=0 else s.S.Zero
def stringify(k):return {str(i-4):str(s.expand(x))for i,x in enumerate(k)}
def pre():
    # -exp(-gamma b)/(2 Gamma(2+b))
    return [-s.S.Half,s.S.Half,s.zeta(2)/4-s.S.Half,
            s.S.Half-s.zeta(2)/4-s.zeta(3)/6,
            -s.S.Half+s.zeta(2)/4+s.zeta(3)/6-s.zeta(2)**2/16+s.zeta(4)/8]

def combine():
    inputs={n:read(n)for n in SOURCES}
    hashes={f'v20{n}.json':sha256((results/f'v20{n}.json').read_bytes()).hexdigest()for n in SOURCES}
    mid=read('backrad_high_rr')
    lead_lp={c:s.sympify(q)for c,m,j,q in read('backrr_lead')['log']if m==3 and j==1}
    lead_nlp={c:s.sympify(q)for c,m,j,q in read('backrr_join')['projection1']['log_raw']if m==3 and j==1}
    B=pre()
    tab={};check={}
    for c in colors:
        raw={}
        for k in ('3','2'):
            a=[sum(coeff(t[k][c],j)for t in inputs.values())for j in range(-4,1)]
            raw[k]=[s.expand(sum(B[i-j]*a[j]for j in range(i+1)))for i in range(5)]
        LP=raw['3'];NL=raw['2']
        E=[s.expand(NL[j]+5*LP[j]+5*f(LP,j-5))for j in range(5)]
        J=[0]+list(map(s.sympify,mid[c]['lp']))
        H=[s.expand(E[j]-2*LP[j]-3*f(LP,j-5)-2*J[j])for j in range(5)]
        check[c]=[str(s.expand(LP[0]-lead_lp.get(c,0))),str(s.expand(H[0]-lead_nlp.get(c,0)))]
        tab[c]=dict(lp=stringify(LP),nlp=stringify(E),x_nlp=stringify(H),z5h_nlp=stringify(NL))
    assert all(a==['0','0']for a in check.values()),check
    return dict(scope='RR m=3 j=1. lp and nlp multiply y^(-1+3b) log y and y^(3b) log y in E. x_nlp multiplies x^(3b) log x in z^3 E, x=y/z. z5h_nlp is nlp in z^(5+5b) E.',sha256=hashes,
                coefficients=tab,leading_mellin_difference=check)
if __name__=='__main__':
    out=combine()
    (results/'v20backrrone.json').write_text(json.dumps(out,indent=1)+'\n',encoding='utf8')
    print('leading differences',out['leading_mellin_difference'])
