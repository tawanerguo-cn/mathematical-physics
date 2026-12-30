"""Symbolic and numerical verification. python tests/test_polar_tree.py --report"""
from pathlib import Path
import sys,json
import sympy as s
from mpmath import mp
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))
from polar_tree import AR,eigen,longitudinal,tensor,w_moment,fixed_axis,local,contacts
import lo

POINTS=['.01','.05','.10','.25','.50','.75','.90','.95','.99']


def test_projected_trace():
    # a is a contracted gluon Lorentz index, 1 and 2 are lightlike momenta.
    # P=q-2, R=q-1, e transverse to q. tr(1)=4, metric (+---).
    A,B,x,y,k=s.symbols('A B u v xi')
    S=1-A-B
    basis={1:[1,0,0,0],2:[0,1,0,0],'P':[0,-1,1,0],
            'R':[-1,0,1,0],'e':[0,0,0,1]}
    G=s.Matrix([[0,S/2,(1-A)/2,x],[S/2,0,(1-B)/2,y],
                [(1-A)/2,(1-B)/2,1,0],[x,y,0,-k]])
    dot={(i,j):(s.Matrix(v).T*G*s.Matrix(u))[0,0] for i,v in basis.items() for j,u in basis.items()}
    def tr(v):
        if not v:return s.Integer(4)
        return sum((-1)**(j-1)*contract(v[0],v[j],v[1:j]+v[j+1:]) for j in range(1,len(v)))
    def contract(i,j,rest):
        if i==j=='a':return 4*tr(rest)
        if 'a' in (i,j):
            m=i if i!='a' else j
            return tr([m if x=='a' else x for x in rest])
        return dot[i,j]*tr(rest)
    graphs=([['a','P','e'],['e','R','a']])
    V=[[s.expand(-tr([1]+i+[2]+j[::-1])) for j in graphs] for i in graphs]
    assert s.expand(V[0][0]-4*k*A*B+16*B*y*(x+y))==0
    assert s.expand(V[1][1]-4*k*A*B+16*A*x*(x+y))==0
    assert s.expand(V[0][1]-V[1][0])==0
    assert s.expand(-V[0][1]-4*k*S+8*((1-B)*x*x+(1-A)*y*y-(A+B)*x*y))==0
    total=V[0][0]/B**2+V[1][1]/A**2-2*V[0][1]/(A*B)
    assert s.cancel(total-4*(k*((1-A)**2+(1-B)**2)-4*(x*x+y*y))/(A*B))==0


def test_exact():
    t,w,u,L=s.symbols('t w u L',positive=True)
    v=1-w
    y=(1-t)/(1-w*t)
    h=2-t-y
    D=(1-t)*(1-y)*(1-h)
    assert s.cancel(D-w*v*t*t*y*y)==0
    def integrate(expr):
        z=s.cancel(expr.subs(t,(1-u)/w)/w)
        n,d=s.fraction(z)
        (k,b),=s.Poly(d,u).terms()
        total=0
        for (j,),a in s.Poly(n,u).terms():
            i=j-k[0]+1
            total+=a/b*((1-v**i)/i if i else -L)
        return s.factor(total)
    a=integrate((t**3+y**3+h**3)/(2*w*v*(1-w*t)))
    r=integrate(2*h*t*y/(1-w*t))
    assert s.cancel(a-(3-2*w)*(3*w*(2-3*w)+2*(2*w*w-6*w+3)*L)/(2*v*w**5))==0
    assert s.cancel(r-2*(w*(6-5*w)+2*v*(3-w)*L)/w**4)==0
    assert s.cancel(r-integrate(4*t*(1-t)**2/(1-w*t)**2))==0
    p=w*a-r
    d=v*a+r
    ll=3*(v*p+w*d)/2
    assert s.cancel(d-(w*(9-15*w/2-w*w)+(9-12*w+2*w*w)*L)/w**5)==0
    assert s.cancel(ll-3*(-2*w**3-5*w**2+6*w+(6-8*w)*L)/(2*w**4))==0
    j=s.Symbol('j',integer=True,nonnegative=True)
    lk=3*(j+7)/((j+3)*(j+4))
    for shift,prim,value in [(2,(15/(j+2)-9/(j+3))/2,s.Rational(9,4)),
                            (1,3/(j+1)+3/(j+2)-3/(j+3),s.Rational(7,2))]:
        assert s.cancel(lk/(j+shift)-prim+prim.subs(j,j+1))==0
        assert prim.subs(j,0)==value and s.limit(prim,j,s.oo)==0
    dk=(j*j+15*j+32)/((j+3)*(j+4)*(j+5))
    rk=8*(j+1)/((j+2)*(j+3)*(j+4))
    prim=-11/(j+2)+18/(j+3)-6/(j+4)+4/(j+2)**2
    assert s.cancel(dk*(2/(j+3)-1/(j+2))-rk/(j+2)-prim+prim.subs(j,j+1))==0
    assert prim.subs(j,0)==0 and s.limit(prim,j,s.oo)==0
    assert s.integrate(2*3*t/2+6*(1-t),(t,0,1))==s.Rational(9,2)
    assert s.integrate((2*3*t/2+6*(1-t))*t/2,(t,0,1))==1
    return {'A':str(a),'R':str(r),'plus':str(s.factor(p)),'minus':str(s.factor(d)),
            'longitudinal':str(s.factor(ll)),
            'series':{name:[str(s.series(q.subs(L,s.log(v)),w,0,6)),
                                str(s.series(q.subs(L,s.log(v)).subs(w,1-u),u,0,5))]
                      for name,q in [('A',a),('R',r),('plus',p),('minus',d),('longitudinal',ll)]}}


def direct_trace(w,order):
    eye=np.eye(2)
    zero=np.zeros_like(eye)
    sigma=[np.array(x) for x in ([[0,1],[1,0]],[[0,-1j],[1j,0]],[[1,0],[0,-1]])]
    gamma=np.array([np.block([[eye,zero],[zero,-eye]])]+[np.block([[zero,m],[-m,zero]]) for m in sigma])
    eta=np.array([1,-1,-1,-1])
    def dot(v):
        return np.einsum('xa,aij->xij',v*eta,gamma)
    def block(v):
        return gamma[None,:,None]@dot(v)[:,None,None]@gamma[None,None,:]
    x,weights=np.polynomial.legendre.leggauss(order)
    t=(x+1)/2
    y=(1-t)/(1-w*t)
    n,m=np.array([1,np.sqrt(1-w),np.sqrt(w),0]),np.array([1,np.sqrt(1-w),-np.sqrt(w),0])
    q=np.array([1,0,0,0])
    p=t[:,None]*n/2
    r=y[:,None]*m/2
    k=q-p-r
    res=np.zeros((3,3),dtype=complex)
    ward=0.
    # The three choices of the gluon label once each. Use the actual
    # polarization tensor of the photon without any eigenvalue ansatz.
    for p1,p2,g in [(p,r,k),(p,k,r),(r,k,p)]:
        A=(1-2*p1[:,0])[:,None,None,None,None]
        B=(1-2*p2[:,0])[:,None,None,None,None]
        O=block(q-p2)/B-block(q-p1).swapaxes(1,2)/A
        bar=gamma[0]@O.conj().swapaxes(-1,-2)@gamma[0]
        M=dot(p1)[:,None,None]@O@dot(p2)[:,None,None]
        gl=np.einsum('xamij,xa->xmij',M,eta*g)
        cur=np.linalg.norm(M.reshape(order,-1),axis=1)
        err=np.maximum(np.linalg.norm(gl.reshape(order,-1),axis=1),
                       np.linalg.norm(M[:,:,0].reshape(order,-1),axis=1))/cur
        ward=max(ward,err.max())
        shape=-3*np.einsum('xamij,xanji,a->xmn',M,bar,eta)/8
        J=(t*y)**2/(2*(1-w*t))
        res+=np.einsum('x,xmn->mn',weights*J/2,shape[:,1:,1:])
    target=np.array(list(map(float,eigen(str(w)))))
    rel=max(abs(np.diagonal(res)/target-1))
    offdiag=np.max(abs(res-np.diag(res.diagonal())))
    return dict(w=w,n=order,direct=list(map(float,np.diagonal(res).real)),
                max_relative=float(rel),max_off_diagonal=float(offdiag),max_ward=float(ward))


def test_direct():
    rows=[direct_trace(float(z),128) for z in POINTS]
    assert max(i['max_relative'] for i in rows)<1e-10
    assert max(i['max_ward'] for i in rows)<1e-10
    assert max(i['max_off_diagonal'] for i in rows)<1e-10
    return rows


def test_moments():
    with mp.workdps(38):
        direct=[mp.quad(lambda w:w**n*longitudinal(w),[0,mp.mpf('0.25'),mp.mpf('0.8'),1]) for n in (0,1)]
        assert abs(direct[0]-mp.mpf('3.5'))<mp.mpf('1e-34')
        assert abs(direct[1]-w_moment()[1])<mp.mpf('1e-34')
        transverse=mp.quad(lambda w:mp.sqrt(w*(1-w))*fixed_axis(w)[2],[0,mp.mpf('.25'),mp.mpf('.8'),1])
        assert abs(transverse)<mp.mpf('1e-34')
        for norm in (False,True):
            for j in (0,1):
                ac,bc=contacts(1-j,1,normalized=norm)
                a,b=w_moment(normalized=norm)
                assert abs((-direct[j]/2+ac)-(2-j)*a)<mp.mpf('1e-34')
                assert abs((direct[j]+bc)-(2-j)*b)<mp.mpf('1e-34')
        return dict(L=[mp.nstr(x,37) for x in direct],transverse=mp.nstr(transverse,6))


def test_points():
    with mp.workdps(55):
        rows=[]
        for x in POINTS+['1e-28','0.'+'9'*28]:
            w=mp.mpf(x)
            a,r=AR(x)
            ref=lo.stripped(w)
            diff=abs(a/ref-1)
            assert diff<mp.mpf('1e-24')
            e=eigen(x)
            assert all(q>0 for q in e)
            assert abs((e[0]+e[1])/e[2]-1)<mp.mpf('1e-53')
            assert abs(sum(e)/(3*a)-1)<mp.mpf('1e-53')
            n,m=[mp.sqrt(1-w),mp.sqrt(w),0],[mp.sqrt(1-w),-mp.sqrt(w),0]
            cart=tensor(n,m)
            assert max(abs(cart[i,i]/e[i]-1) for i in range(3))<mp.mpf('1e-24')
            assert mp.norm(cart-tensor(m,n))<mp.mpf('1e-24')
            a0,h,g=fixed_axis(x)
            mfix=[1-2*w,2*mp.sqrt(w*(1-w)),0]
            raw=tensor([1,0,0],mfix)
            assert mp.norm(raw-local(x,1,0,0))/(1+a0)<mp.mpf('1e-24')
            assert mp.norm(local(x,1,1,1)-mp.matrix([[h,g,0],[g,-h,0],[0,0,0]]))<mp.mpf('1e-24')
            rows.append(dict(w=x,eigen=[mp.nstr(u,38) for u in e],A=mp.nstr(a,38),R=mp.nstr(r,38),
                             trace_relative=mp.nstr(diff,6)))
        return rows


if __name__=='__main__':
    test_projected_trace()
    data=dict(exact=test_exact(),points=test_points(),traces=test_direct(),moments=test_moments())
    print('max direct errors',*[max(r[k] for r in data['traces']) for k in
          ('max_relative','max_off_diagonal','max_ward')])
    print('moments',data['moments'])
    if '--report' in sys.argv:
        (ROOT/'results/polar_tree.json').write_text(json.dumps(data,indent=2)+'\n')
