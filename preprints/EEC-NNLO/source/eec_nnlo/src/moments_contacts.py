"""Full EEC V0,3 except the five unresolved quark jet constants."""
from moments_sia_reduce import targets,ROOT
from endpoints import CF,CA,F,S,_read
from moments_sia import tab, kernel
from moments_gpl import shuffle
import sympy as s
from functools import lru_cache
import json

@lru_cache(None)
def log_kernel(i,j,k,w,r):
    if not r:return kernel(2,i,j,k,w)
    if w==(8,):return 0
    pref=s.factorial(r)
    if w and w[0]>=9:
        m=w[0]-9
        w=(1,)*m
        j=-1
        pref*=-s.factorial(m)
    return pref*sum(c*kernel(2,i,j,k,w1) for w1,c in shuffle(w,(0,)*r).items())

def terms(repl):
    dmz={k:_read(v) for k,v in json.loads((ROOT/'data/endpoints_dmz.json').read_text()).items()}
    def hard(n,log_power):
        ret=[0,0]
        for label,arr in tab.items():
            for u,w,c in arr:
                d,f,a,r,h,i,j,k,*z=u
                if d!=n:continue
                assert not h
                g=s.Rational(c)*dict(g=s.Rational(1,4),v=s.Rational(1,2),p=F)[label[1]]
                for t,q in enumerate(z,2):
                    if q:g*=s.zeta(t)**q
                ret[int(label[1]=='g')]+=g*CF**f*CA**a*F**r*log_kernel(i,j,k,tuple(w),log_power)
        return s.Matrix([s.expand(x.xreplace(repl)) for x in ret])
    L=s.symbols('L')
    jet=[s.Matrix([[1,1]])]
    for n in (1,2):
        rhs=s.zeros(1,2)
        for j in range(n):
            p=n-j-1
            for d in range(j+1):
                gamma=s.Matrix([[dmz['d'*d+'gT'+a+b+str(p)] for b in 'qg'] for a in 'qg'])
                rhs+=2**d*jet[j].diff(L,d)*gamma
            rhs-=j*dmz['b_'+str(p)]*jet[j]
        jet.append(rhs.applyfunc(lambda t:t.integrate(L))+s.Matrix([[dmz['J_'+i+'_'+str(n)] for i in 'qg']]))
    mixed=0
    for m in (1,2):
        for r in range(m+1):
            mixed+=2**r*(jet[m].diff(L,r).subs(L,0)*hard(3-m,r))[0]/s.factorial(r)
    mixed=s.expand(mixed/8)
    emv=_read(json.loads((ROOT/'data/endpoints_emv.json').read_text())['v0'][3]).subs({k:0 for k in s.symbols('hg hq jq')})
    print('mixed - EMV',s.expand(mixed-emv),flush=True)
    assert s.expand(mixed-emv)==0
    return mixed

def run():
    from moments_euler import generate
    known={(-1,):s.log(2)}
    for i in range(2,6):generate(i,known)
    repl={s.Symbol('G'+''.join('M' if e==-1 else str(e) for e in w)):c for w,c in known.items()}
    mixed=terms(repl)
    hard=json.loads((ROOT/'results/moments_sia_reduced.json').read_text())
    jetff=s.sympify(json.loads((ROOT/'results/moments_hard.json').read_text())['Jq3_ff'])
    known_ff=s.sympify(json.loads((ROOT/'results/moments_v0.json').read_text())['leading_nf'][2]['delta'])
    known_s=s.sympify(json.loads((ROOT/'results/moments_singlet_reduced.json').read_text())['V0_over_kappa'])
    out={}
    tex=[]
    for key in ('FFF','FFA','FAA','FFf','FAf','ff','S'):
        color=targets[key]
        H=s.sympify(hard[key]['exact'])
        X=mixed.coeff(color)
        base=s.expand(X+H/8)
        jet={'ff':jetff,'S':s.Integer(0)}.get(key,s.Symbol('J_'+key))
        coeff=s.expand(base+jet/16)
        if key=='ff':assert s.expand(coeff-known_ff)==0
        if key=='S':assert s.expand(coeff-known_s)==0
        out[key]=dict(color=str(color),V0=str(coeff),known_base=str(base),mixed_in_a=str(X),H3_in_h=str(H),unknown_Jq3_in_h=key not in ('ff','S'))
        print(key,coeff,flush=True)
        val=s.latex(base if key not in ('ff','S') else coeff)
        tex.append('| '+key+' | $'+val+'$ | '+('$J_{'+key+'}/16$' if key not in ('ff','S') else '已代入')+' |')
    (ROOT/'results/moments_contacts.json').write_text(json.dumps(out,indent=2))
    (ROOT/'data/moments_contacts_table.md').write_text('\n'.join(tex)+'\n')
if __name__=='__main__':run()
