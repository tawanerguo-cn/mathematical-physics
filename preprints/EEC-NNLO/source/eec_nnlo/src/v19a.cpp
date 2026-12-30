static Real mixed(Inv s,const History &g){
    auto R=[&](const Step &t){
      auto &z=s.s;
      Real A=z[t.i][t.j],B=z[t.j][t.k],C=z[t.i][t.k];
      return .25L/sqrt(sqrt((A/(A+B+C))*(B/(B+C))));
    };
    Real r=R(g.c),c=g.c.density(s,2,g.l,g.m);
    Real p=R(g.b),b=g.b.density(s,2,g.sp);
    Real q=R(g.a),a=g.a.density(s,2);
    return a*b*c*(.4L+.2L*r*p+.2L*r*p*q);
}
extern "C" void run19(int count,double cut,double *x,double *out){
 auto r=histories(NLEG);
 for(int z=0;z<count;z++,x+=9,out+=8){
    event p={};Inv s={};
    if(x[0]<.2)gc[int(20*x[0])].emit(p,x);
    else{
        int mode=x[0]<.6?0:x[0]<.8?1:2;
        double y[9];memcpy(y,x,9*sizeof(double));
        for(int i:{1,2,3,4,6,7})if(mode==2||(mode==1&&i>2))y[i]*=y[i];
        int k=int((x[0]-(mode==0?.2:mode==1?.6:.8))*r.size()*(mode==0?2.5:5.));
        r[max(0,min(k,(int)r.size()-1))].emit(NLEG,p,y);
    }
    Real m=s.fill(p,NLEG),inv=0;
    out[0]=m;if(!(m>cut))continue;
    for(const auto &g:r)inv+=mixed(s,g);
    inv/=r.size();
    for(auto& h:gc)inv+=.05L*h.density(s);
    Real jac=1/inv;
    out[1]=jac;
    Real val[6];folded(p,val);
    if(twirl(p,s,m)){
     Real alt[6];folded(p,alt);
     for(int k=0;k<6;k++)val[k]=(val[k]+alt[k])*.5L;
    }
    for(int k=0;k<6;k++)out[k+2]=jac*val[k];
 }
}
