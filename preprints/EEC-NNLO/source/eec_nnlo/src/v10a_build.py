from v6ab_build import ROOT
import sys
WORK=ROOT/'build/a10'
def build(m,t,patch=None):
    src=(ROOT/'src/v9a_build.py').read_text().split("if __name__")[0].replace("build/a9","build/a10")
    extra=r"""
    spin=(ROOT/'src/v7a_spin.hpp').read_text()
    spin=spin.replace('if(!ok)continue;', '''if(!ok){ 
      Real cutBound=2;
      for(int m:{i,j,k,l}){
          Real T=s[m][i]+s[m][j]+s[m][k]+s[m][l];
          Real cb=1-2*S*inv(I,p[m])/(b*T),sb=sqrt(max(Real(0),1-cb*cb));
          cutBound=min(cutBound,q*T/(2*S)*(1-ca*cb-sa*sb));
      }
      if(cutBound<=support)continue;
      dspin+=coeff*(chi/h-chi0*t/(S0*s[k][l]));
    }''')
    if 'patch' in globals():spin=patch(spin,'spin')
    base=base.replace('#include "v7a_spin.hpp"',spin)
    base=base.replace('extern "C" void storewt_', '#include "v10a.hpp"\nextern "C" void storewt_')
    base=base.replace('sums+=measure(nm,mom)*(*w);','''++cursor;
    for(int id=0;id<6;id++)if(fixes[id].flag&&(cursor==ids[id][0]||cursor==ids[id][1])){
        subraw+=measure(nm,mom)*(*w);
        if(cursor==ids[id][0])sums+=fixes[id].stable;
        return;
    }
    sums+=measure(nm,mom)*(*w);''')
    base=base.replace('sums=0;Real f','''cursor=0;subraw=0;subcheck=0;
    for(int id=0;id<6;id++){
      fixes[id]=Fix10{};fix10(p,id);
      dsoft-=fixes[id].pole;subcheck+=fixes[id].old;
    }
    sums=0;Real f''')
    base=base.replace('real=measure(5,p.data())*f[0];','''real=measure(5,p.data())*f[0];
    if(cursor!=90)abort();
    uncorrected+=abs(subraw-subcheck);''')
    base=base.replace('Real wt=0,sum=0;', 'Real wt=0,sum=0,soft=0,spin10=0,check=0;used=0;')
    base=base.replace('   Est y=fold(p,mask);','''   dspin=dsoft=uncorrected=0;
   Est y=fold(p,mask);
   Real factor=(mask&1)?.5L:1.L;
   soft+=factor*dsoft;spin10+=factor*dspin;check+=factor*uncorrected;
   mask=0;''')
    base=base.replace('z[6]=cnt/wt;', 'z[6]=cnt/wt;z[7]=soft/wt;z[8]=spin10/wt;z[9]=check/wt;z[10]=used;')
    base=base.replace('if(m<=cut)continue;', 'support=cut;if(m<=cut)continue;')
"""
    src=src.replace("    stem='a'+str(mode)",extra+"    stem='a'+str(mode)")
    env={}
    if patch:
        env['patch']=patch
        src=src.replace('build/a10','build/fix10').replace("        flags=['-ffixed", "        if key=='ants':src=patch(src,key)\n        flags=['-ffixed")
    exec(src,env)
    env['build'](m,t,0)
if __name__=='__main__':build(*map(int,sys.argv[1:]))
