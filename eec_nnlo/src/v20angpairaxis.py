"""Generate the analytic endpoint t=0 for the pair projector. No finite-angle fits."""
from v20angpair_gen import code,root
folder=root/'build/v20ang'
def endpoint_kernels():
    gg=(root/'src/v4b_poly.hpp').read_text(encoding='utf-8-sig')
    gg=gg.replace('inline void gg(','inline void ggaxis(').replace('T Z,T *F','T Z,T r,T *F')
    old='const T I=Y*Y/(4*b*c*d*e),J=I/f,S=(Z/f*Y)*(Z/f*Y);'
    assert gg.count(old)==1
    alt='''
    const T P0=Y*Y/(4*(b?b:r)*(c?c:r)*(d?d:r)*(e?e:r));
    const T I=(f?P0:0),J=P0/(f?f:r),S=(f?0:sq(Z/r*Y));'''
    gg=gg.replace(old,alt)
    D=code(3).replace('void tree3(','void tree3axis(').replace('T Z,T *out','T Z,T r,T *out')
    old='T I=1/(128*f*U*U*V*V),S=2*sq(Z/(f*U*V));'
    assert D.count(old)==1
    D=D.replace(old,old.replace('*f*','*r*').replace('(f*','(r*'))
    return gg+'\n'+D
def project(speed=False):
    h=(root/'src/v20angpair.hpp').read_text(encoding='utf-8-sig')
    def rep(key,val):
        nonlocal h
        assert h.count(key)==1,key
        h=h.replace(key,val)
    rep('struct J{',endpoint_kernels()+'\nstruct J{')
    rep('T wt,T ln,Vec&out){','T wt,T ln,Vec&out,T r,T spin){')
    rep('gg(a,b,c,d,e,h,z,X,Y);','''if(r){
            if(a)ggaxis(a,b,c,d,e,h,spin,r,X,Y);
            if(!h)tree3axis(a,b,c,d,e,h,spin,r,Z);
        }else{
        gg(a,b,c,d,e,h,z,X,Y);''')
    rep('tree4(a,e,d,c,b,h,0,I);','tree4(a,e,d,c,b,h,0,I);\n        }')
    rep('H,p,sel?J(-ex0):pq,sel?J(-ex0):pg,sel?J():pf,wt,ln,out);',
        'H,p,sel?J(-ex0):pq,sel?J(-ex0):pg,sel?J():pf,wt,ln,out,t?0:E[0]*E[3]/H,2*c*E[0]*E[1]*E[2]*E[3]/(H*H));')
    rep('T r,T spin){','T r,T spin,T zstable){')
    rep('if(r){\n            if(a)ggaxis','if(k==0&&l==3)z=zstable;\n        if(r){\n            if(a)ggaxis')
    rep('E[3]/(H*H));','E[3]/(H*H),E[0]*E[1]*E[2]*E[3]*(2*c*std::sqrt(t)-t)/(H*H));')
    rep('T A=gate(t/m),B=gate(h/m),C=gate(1/m);','T A=t?gate(t/m):1,B=t?gate(h/m):0,C=t?gate(1/m):0;')
    rep('*t*energy/','*(t?t:1)*energy/')
    rep('T H=0;', '''if(!t&&l!=-1&&l!=0&&l!=3)continue;
            auto emit=[&](const Inv&U,int a,int b,int l,T el,T y=1){
                if(t)return dip(U,a,b,l,y);
                if(U[a][l]&&U[b][l])return T(0);
                return std::exp(-cut*(U[a][l]+U[b][l]/y)/U[a][b])/sq(el);
            };
            T H=0;''')
    rep('T G=dip(L,i0,j0,p);','T G=emit(L,i0,j0,p,P);')
    rep('ey:ex)*dip(L,i0,j0,p)','ey:ex)*emit(L,i0,j0,p,m?e[4]:e[p])')
    rep('T W=dip(S,i0,j0,l);','T W=emit(S,i0,j0,l,E[l]);')
    rep('dip(S,i0,j0,l,f)-W','emit(S,i0,j0,l,E[l],f)-W')
    rep('J quark(T y){return J(2/(1-y)-2+(1-y),1-y);}','J quark(T y0){return J(2/y0-2+y0,y0);}')
    h=h.replace('quark(x)','quark(Q)').replace('quark(y)','quark(x)').replace('quark(Q)','quark(y)')
    rep('T s=a.S[i][j];w+=3*s*(1-s*a.H/(X[i]*X[j]))/a.H;', '''T s=a.S[i][j], A=0,B=0,R=0;
        for(int k=0;k<4;k++)if(k!=i&&k!=j&&k!=a.l){
            A+=a.S[i][k];B+=a.S[j][k];
            for(int l=0;l<k;l++)if(l!=i&&l!=j&&l!=a.l)R+=a.S[k][l];
        }
        w+=3*s*(A*B-s*R)/(X[i]*X[j]*a.H);''')
    if speed:
        h=h.replace('using T=long double;','using T=double;').replace('1.L,t,h','T(1),t,h').replace('.5L*','T(.5)*')
    folder.mkdir(exist_ok=True,parents=True)
    dest='v20angpair_exact'+str(int(speed))+'.hpp'
    (folder/dest).write_text(h,encoding='utf-8')
    return dest
if __name__=='__main__':project()

