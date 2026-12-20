"""六色三体有限转换。Δ=三体天线−三体最小，故余项最小=余项天线+Δ。"""
import csv
import json
from functools import lru_cache
from pathlib import Path
import sympy as s
from mpmath import mp
import v5cp as cp
import v5dp as dp
import v12pair as pair
from ibp_insertions import F,C,f,e,N,n,p,u,K,beta,logz,rep,R
from ibp_vv import colors
from lo import stripped

root=Path(__file__).resolve().parents[1]
res=root/'results'
tags='ABCDEF'
cols=('FFF','FFA','FAA','FFf','FAf','Fff')
y,z,w=dp.y,dp.z,dp.w
hn,he=dp.hN,dp.hE
h1=C*dp.hN1+(C-2*F)*dp.hE1
h2=C*cp.hN2+(C-2*F)*cp.hE2
h=C*hn+(C-2*F)*he
def physical(a,b,c,d,g,k):
    """从剥去 CF 的 A…F 变为项目色列。若来自 EERAD3 接口，先乘 2。"""
    return (4*c,-2*b-4*c,a+b+c,-4*g,2*(d+g),4*k)

def from_layers(row):
    return sum(v*c/F for v,c in zip(physical(*row),colors)).expand()

def to_layers(expr):
    v=s.expand(expr.subs(rep))
    return [v.coeff(n,j).coeff(N,k) for j,k in ((0,2),(0,0),(0,-2),(1,1),(1,-1),(2,0))]

def load(name):
    return json.loads((res/(name+'.json')).read_text())

def minimal():
    """由 v12 的连通项表独立组成插入和紧凑式。各项已除全维三体树。"""
    S=2*F+C
    def rho(j):
        return C*(y**j+z**j)+(2*F-C)*w**j
    def sigma(j):
        return (3*C/4+beta/4)*(y**j+z**j)+3*(2*F-C)*w**j/2
    L=rho(1)
    J=L-3*F-beta/2
    q,L2=logz(2,1,L)
    i0=rho(2)/2+7*F+67*C/18-10*f/9-5*S*p/12
    b=pair.b
    I=pair.k*(S+b*(L+2*pair.dq+pair.dg)+b*b*rho(2)/2)
    assert not s.expand(I.expand().coeff(b,2).subs(pair.Z,p/6)-i0)
    assert not s.expand(I.expand().coeff(b,1)-J)
    tab=load('v12pair')
    sub={pair.A:y,pair.B:z,pair.H:w,pair.Z:p/6,pair.V:u}
    loc={str(x):x for x in (*sub,F,C,f)}
    conn=sum(s.sympify(x,locals=loc).xreplace(sub)*e**j
             for tag in ('connected_R','connected_V') for j,x in zip(tab['powers'],tab[tag]))
    assert s.expand(conn+L2)==0
    # (I+q)^2/2-q^2/2+I h(ε)，正次幂 I 对此和的常数项无贡献。
    ins=conn+(i0**2-q**2)/2+(i0-q)*(h+e*h1+e**2*h2)
    D0=-rho(2)/2+sigma(1)+7*p*S/12
    D1=rho(3)/6-sigma(2)/2-7*p*J/12+u*S/3
    X=beta*D1/2+K*D0+p*(beta*J/4-K*S/4)/4-7*u*beta*S/24
    compact=X+(i0**2-D0**2)/2+(i0+D0)*h
    return ins,compact,i0

@lru_cache(None)
def exact():
    """独立比较插入差与三体紧凑差，全部量按全维树取比。"""
    ins,compact,i0=minimal()
    # 路线一只用 v5 的原始天线插入。路线二读回 v5 已加 VV 算符的有限值。
    a,b,c,k=cp.insertion()
    d,g=dp.insertion()
    ant=from_layers([sum(v*e**j for j,v in zip(range(-4,1),dp.coeffs(x)))
                     for x in (a,b,c,d,g,k)])
    diff=dp.coeffs(ant-ins)
    assert not any(diff[:-1])
    delta=diff[-1]
    assert not delta.has(dp.hN1,dp.hE1,cp.hN2,cp.hE2)
    v5=load('v5cp')['three']|load('v5dp')['three']
    old=[s.sympify(v5[t]['sum'][-1]) for t in ('A','B','C','DR','ER','F')]
    assert s.expand(delta+compact-from_layers(old))==0
    assert s.expand(delta-delta.xreplace({y:z,z:y}))==0
    # 一圈硬部的系数应等于两种单次插入的差。
    iant=dp.coeffs((C*(dp.D(y)+dp.D(z))+2*f*(dp.E(y)+dp.E(z)))/2+(2*F-C)*dp.A(w))[-1]
    shift=s.expand(iant-i0)
    scalar=delta.subs({hn:0,he:0})
    assert s.expand(delta-scalar-shift*h)==0
    assert s.expand(from_layers(to_layers(delta))-delta)==0
    layers=to_layers(delta)
    out=[s.expand(t) for t in physical(*layers)]
    # Fff 的 VV 完全是耦合重整化项，除全维树后无常数项。
    assert s.expand(out[-1]-2*(y*y+z*z)/9+4*(y+z)/3+4*p/27-R(314,81))==0
    assert s.expand(ins).coeff(f,2).coeff(e,0)==R(50,81)
    return dict(delta_per_tree_AF=dict(zip(tags,map(str,layers))),
                delta_per_tree=dict(zip(cols,map(str,out))),single_shift=str(shift),
                scalar_per_tree=dict(zip(tags,map(str,to_layers(scalar)))),
                insertion_poles=[list(map(str,to_layers(v))) for v in diff[:-1]],
                compact_minus_insertion=list(map(str,to_layers(s.expand(from_layers(old)-compact-delta)))))

@lru_cache(None)
def kernels():
    expr=[s.sympify(t) for t in exact()['delta_per_tree'].values()]
    kernel=s.lambdify((y,z,w,p,u,hn,he),expr,'mpmath',cse=True)
    hard=s.lambdify((dp.Y,dp.Z,y,z,w,p,dp.dy,dp.dz,dp.dw),list(dp.hard().values()),'mpmath',cse=True)
    return kernel,hard

def density(Y,Z,W):
    """三条边依次是夸胶、反夸胶、夸反夸。返回已乘 T0 的六色转换量。"""
    if min(Y,Z,W)<=0 or abs(Y+Z+W-1)>32*mp.eps:
        raise ValueError('需要正的无量纲三体不变量且和为一')
    kernel,hard=kernels()
    logs=tuple(map(mp.log,(Y,Z,W)))
    dilogs=[mp.polylog(2,1-v) for v in (Y,Z,W)]
    HN,HE=hard(Y,Z,*logs,mp.pi**2,*dilogs)
    tree=Y/Z+Z/Y+2*W/(Y*Z)
    return [tree*t for t in kernel(*logs,mp.pi**2,mp.zeta(3),HN,HE)]

@lru_cache(None)
def nodes(order,dps):
    with mp.workdps(dps):
        x,wt=mp.gauss_quadrature(order,'legendre')
        return tuple(((1+t)/2,v/2) for t,v in zip(x,wt))

def angle(zz,order=96,dps=44):
    """折叠到 x_i≤x_j，三个不变量轮流担任 W。仅用于开角。"""
    with mp.workdps(dps):
        a=mp.mpf(str(zz))
        if not 0<a<1:
            raise ValueError('需要开角 0<z<1')
        tmax=1/(1+mp.sqrt(1-a))
        out=[mp.zero]*6
        for v,wt in nodes(order,dps):
            t=tmax*v**6
            D=1-a*t
            x=(1-t)/D
            # 折叠两支，夸克反夸克交换对称，每个 W 有两条等权路由。
            wt*=2*6*t/v*(t*x)**2/(2*D)
            i,j,k=a*t*x,(1-a)*t/D,1-t
            for Y,Z,W in [(j,k,i),(i,k,j),(i,j,k)]:
                for m,val in enumerate(density(Y,Z,W)):
                    out[m]+=wt*val
        return out

def local():
    """独立的一圈泡盒实现核验 h_N、h_E 的符号和归一。"""
    from ibp_vv import hard
    rows=[]
    for Y,Z in [('0.2','0.35'),('0.11','0.05'),('0.44','0.4'),('0.002','0.92'),('0.333','0.333')]:
        Y,Z=map(mp.mpf,(Y,Z))
        W=1-Y-Z
        T0=Y/Z+Z/Y+2*W/(Y*Z)
        hf,hg=(q[0] for q in hard(Y,Z,W))
        logs=tuple(map(mp.log,(Y,Z,W)))
        dilogs=[mp.polylog(2,1-v) for v in (Y,Z,W)]
        hn_,he_=kernels()[1](Y,Z,*logs,mp.pi**2,*dilogs)
        dev=max(abs(hn_-(hg+hf/2)/T0),abs(he_+hf/(2*T0)))
        assert dev<mp.mpf('1e-42')
        rows.append(dict(Y=str(Y),Z=str(Z),hN=mp.nstr(hn_,26),hE=mp.nstr(he_,26),max_abs_error=float(dev)))
    return rows

def reference():
    with (res/'reference_vv.csv').open() as handle:
        data={(r['z'],r['layer']):r for r in csv.DictReader(handle)}
    def col(point,key):
        return [2*t for t in physical(*(mp.mpf(data[point,tag][key]) for tag in tags))]
    return col

def combine(terms,nc=3,nf=5):
    cf=(nc-1/mp.mpf(nc))/2
    tf=mp.mpf(nf)/2
    return mp.fdot(terms,(cf**3,cf**2*nc,cf*nc**2,cf**2*tf,cf*nc*tf,cf*tf**2))

def points():
    ref=reference()
    raw=load('ibp_raw')['points']
    old=load('v12finite')['points']
    ledger=load('v12ledger')['points']
    out={}
    for az in (root/'data/nine_z.txt').read_text().split():
        lo=angle(az,72,36)
        delta=angle(az,112,46)
        # 独立数表的 R 项无需 20 或 11。另比较含两者的全三体差。
        ant=ref(az,'r8_32')
        ant_R=ref(az,'r8_32_FR')
        minimal3=list(map(mp.mpf,old[az]['three_body']))
        catani=list(map(mp.mpf,raw[az]['catani_finite']))
        difference=[a-b for a,b in zip(ant,minimal3)]
        r_difference=[a-b+c for a,b,c in zip(ant_R,minimal3,catani)]
        def signed(v):
            return [a-b for a,b in zip(delta,v)]
        def scaled(v):
            return float(max(abs(x)/(1+abs(q)) for x,q in zip(signed(v),delta)))
        grid,err,errR=map(scaled,(lo,difference,r_difference))
        print(az,'grid',grid,'total',err,'R',errR,flush=True)
        assert max(grid,err,errR)<2e-11
        # Fff 三体独立闭式。用存档泡与一次 UV 的余项检查正负号。
        f3=50*stripped(az)/81
        assert abs(f3-minimal3[-1])/(1+f3)<mp.mpf('2e-15')
        q=ledger[az]['Fff']
        min_res=mp.mpf(q['subtracted_real'])+mp.mpf(q['subtracted_virtual'])
        ant_res=mp.mpf(q['analytic'])-ant[-1]
        diff=min_res-ant_res-delta[-1]
        assert abs(diff)/(1+abs(q['analytic']))<mp.mpf('1e-9')
        out[az]=dict(delta=list(map(float,delta)),delta_high_precision=[mp.nstr(v,21)for v in delta],
                     delta_Nc3_nf5=float(combine(delta)),v12_minimal=list(map(float,minimal3)),
                     reference_antenna=list(map(float,ant)),reference_delta=list(map(float,difference)),
                     signed_difference=list(map(float,signed(difference))),
                     signed_difference_R=list(map(float,signed(r_difference))),
                     max_scaled=err,max_scaled_R=errR,grid_scaled=grid,
                     Fff=dict(minimal_exact=float(f3),minimal_remainder_from_bubble=float(min_res),
                              antenna_remainder_inferred=float(ant_res),difference=float(diff)),
                     full_C=None)
    return out

def moment():
    """Fff 加权矩的独立解析积分，核验颜色和每对因子。"""
    Y,Z=dp.Y,dp.Z
    den=(1-Y-Z)/(Y+Z)*((1-Z)/(1-Y)+(1-Y)/(1-Z))
    L=-Y+4+2/(Y-1)-4/(Y+1)
    # 对 Z 做偏分式积分。两个简单极点分别产生 ±ln Y。
    zz=-Y*(Y-1)/(Y+1)
    zy=-2*(Y*Y+1)/(Y*Y-1)
    assert not s.cancel(den-zz/(Z-1)-zy/(Y+Z)-(2-Z)/(Y-1))
    assert not s.cancel(L-zz+zy)
    assert not s.cancel(s.integrate((2-Z)/(Y-1),(Z,0,1-Y))+(Y+3)/2)
    def M(j):
        r=R(1,2)**(j+2)
        return (-1)**(j+1)*s.factorial(j)*(r+R(3,2)+(j+1)*(4-r-(6-8*r)*s.zeta(j+2)))
    m0,m1,m2=map(M,range(3))
    delta=((R(314,81)-4*s.pi**2/27)*m0-8*m1/3+4*m2/9).expand()
    mini=(50*m0/81).expand()
    ant=(mini+delta).expand()
    total=s.sympify(load('moments_exact')['total'][2]['exact'])/6
    assert s.expand(6*m0-s.sympify(load('moments_exact')['total'][0]['exact']))==0
    def val(x):
        return dict(exact=str(x),decimal=str(x.evalf(35)))
    gpl=8*mp.mpf(load('amplitude_qqg_ns_weight')['F']['decimal'])
    with (res/'reference_vv_moments.csv').open() as handle:
        for r in csv.DictReader(handle):
            if (r['precision'],r['n'],r['end'],r['tail'],r['y0'],r['k'])==('r8','24','8','4','0','0'):
                ref=mp.mpf(r['VV_Cff'])/2
                break
        else:
            raise ValueError('未找到三体矩参照')
    err=abs(mp.mpf(str(ant.evalf(45)))-gpl)
    err_ref=abs(mp.mpf(str(ant.evalf(45)))-ref)
    assert err<mp.mpf('1e-34') and err_ref<mp.mpf('1e-7')
    return dict(weight='z(1-z)',M=[val(j) for j in (m0,m1,m2)],delta=val(delta),
                minimal3=val(mini),antenna3=val(ant),full_inherited=val(total),
                remainder_minimal_inferred=val((total-mini).expand()),
                remainder_antenna_inferred=val((total-ant).expand()),
                abs_error_antenna_gpl=float(err),abs_error_antenna_r8=float(err_ref))

def run():
    with mp.workdps(54):
        return dict(scope='三体，Born CDR，mu=Q，开角 dz。delta=天线−最小，余项最小=余项天线+delta。未计算其余色的四、五体有限余项。',
                    colors=cols,layer_order=tags,log_order='y=ln s13/Q², z=ln s23/Q², w=ln s12/Q²',
                    symbols='pi2=π²，zeta3=ζ(3)，hN,hE 为除树后的一圈有限项，见 v5dp.hard()',
                    powers=[-4,-3,-2,-1],exact=exact(),hard_checks=local(),
                    projection='半区 Gauss-Legendre，72 点 36 位与 112 点 46 位，缩放分母 1+abs(delta)。保存位数不代表误差保证。',
                    reference='reference_vv.csv r8_32 或 r8_32_FR，后者扣除 v12finite.json three_body 减 ibp_raw.json catani_finite。',
                    Fff_moment=moment(),points=points())

if __name__=='__main__':
    data=run()
    (res/'v13scheme.json').write_text(json.dumps(data,indent=1,ensure_ascii=False)+'\n')
