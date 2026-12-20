"""Generate an extra order for all B4 using v4b sector geometry; no edits to upstream code."""
from v4b_codegen import *
from v4b_grid import diff
from itertools import permutations,combinations
import json,subprocess,time,sys
path=ROOT/'build/cone9'
def rational(tag):
    a,b,c,d,e,f=C.gens()
    M={12:f,13:b+c+f,14:d+e+f}
    powers={12:2,13:2,14:2}
    if tag==4:
        M.update({6:d,7:a+b+d});powers.update({12:1,6:1,7:1,13:1})
    vals=[C.constant(0) for _ in range(4)]
    for i,dn,n,P in rows():
        if i!=tag:continue
        z=P*prod(x**(powers[k]-dn.count(k)) for k,x in M.items())
        for j in range(n+1):vals[j]+=comb(n,j)*4**(n-j)*(-2)**j*z
    if tag==3:
        spin=(b*e-c*d)**2*sum(C.gens())
        for j,t in enumerate([-2,2]):vals[j]-=t*spin
        assert all(not p%f for p in vals)
        vals=[p//f for p in vals]
    return vals
def code(tag):
    alpha='abcdef'
    def horner(P):
        if not P:return '0'
        if len(P)==1 and sum(next(iter(P)))==0:return str(next(iter(P.values())))
        i=max(range(6),key=lambda i:sum(q[i]>0 for q in P))
        a={};b={}
        for h,c in P.items():
            if h[i]:
                r=list(h);r[i]-=1;a[tuple(r)]=c
            else:b[h]=c
        v=alpha[i]+'*('+horner(a)+')'
        if b:v+=' + ('+horner(b)+')'
        return v
    text='inline void tree%d(T a,T b,T c,T d,T e,T f,T Z,T *out){ T U=b+c+f,V=d+e+f;' % tag
    if tag==3:text+='T I=1/(128*f*U*U*V*V),S=2*sq(Z/(f*U*V));out[0]-=S;out[1]+=S;'
    else:text+='T I=1/(512*d*f*(a+b+d)*U*V*V);'
    for j,p in enumerate(rational(tag)):
        if tag==4 and j>2:continue
        assert all((128*w).q==1 for v,w in p.terms())
        text+='out[%d]+=(%s)*I;\n'%(j,horner({tuple(map(int,v)):int(w*128)for v,w in p.terms()}))
    return text+'}\n'
def build():
    path.mkdir(exist_ok=True,parents=True)
    s=(ROOT/'src/v4b_gg.cpp').read_text()
    s=s.replace('array<T,8>','array<T,20>').replace('T *A){','T *A,bool ex){')
    calls='\n'.join(t.replace('gg(','tree3(').replace(',F,A);',',A+5);')for t in s.splitlines()if 'gg(' in t)
    L='gbcdem'
    for p in permutations(range(4)):
        pairs=list(combinations(range(4),2))
        order=','.join(L[pairs.index(tuple(sorted((p[i],p[j]))))]for i,j in pairs)
        calls+='\nif(ex)tree4('+order+',0,A+10);'
    s=s.replace('using V=',code(3)+code(4)+'using V=').replace('gg(g,a','gg(g,a').replace('gg(g,b,c,d,e,m,X,F,A);',calls+'\ngg(g,b,c,d,e,m,X,F,A);')
    s=s.replace('out.data()+4);','out.data()+5,X!=tiny && Y!=tiny);')
    s=s.replace('T p[4]={1,l,c2+l*l/2,c3+c2*l+l*l*l/6};','T c4=.25L-4*sq(pi*pi)/90;T p[5]={1,l,c2+l*l/2,c3+c2*l+l*l*l/6,c4+c3*l+c2*c2/2+c2*l*l/2+l*l*l*l/24};')
    s=s.replace('k:{0,4}','k:{0,5,10,15}').replace('int i=3;i>=0','int i=4;i>=0').replace('j<8;j++','j<20;j++')
    s=s.replace('T s=X[k]-O[k],t=Y[k]-O[k];','''for(int m=0;m<=3;m++){
                      T sx=0,sy=0,rx=1,ry=1;
                      for(int y=0;y<=m;y++){
                        sx+=rx*(X[k+m-y]-O[k+m-y]);sy+=ry*(Y[k+m-y]-O[k+m-y]);
                        rx*=dx/(y+1);ry*=dy/(y+1);
                      }
                      res[k+1+m]-=h*(sx/2+sy/4);
                    }continue;
                    T s=X[k]-O[k],t=Y[k]-O[k];''')
    s=s.replace('res[k+3]+=w*(t+d*f);','res[k+3]+=w*(t+d*f); res[k+4]+=w*(R[k+2]-A[i][k+2]-B[j][k+2]+O[k+2]+d*t+d*d*f/2);')
    (path/'b.cpp').write_text(s)
    subprocess.run(['g++','-march=native','-O3','-std=c++17','-I'+str(ROOT/'src'),str(path/'b.cpp'),'-o',str(path/'b')],check=True)
def evaluate(z,n):
    row=list(map(float,subprocess.check_output([str(path/'b'),str(z),str(n)]).split()))
    assert len(row)==20
    return [row[5*i:5*i+5]for i in range(4)]
if __name__=='__main__':
    from itertools import combinations
    build()
    for n in [10,14,18,22]:
        s=time.monotonic()
        print(n,evaluate(.5,n),time.monotonic()-s,flush=True)
