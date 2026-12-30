"""Machine-kernel checks of two-scale Gauss moments and shifted Mellin cardinals."""
from pathlib import Path
import json,subprocess
from mpmath import mp
from v20vvbulk_build import folder,root

def check():
    folder.mkdir(exist_ok=True,parents=True)
    core=(root/'src'/'v20vvbulk.cpp').read_text(encoding='utf-8')
    tri=(root/'src'/'v20vvbulk_tri.hpp').read_text(encoding='utf-8')
    src=core[:core.index('#include "geometry.hpp"')]
    src+='using Jet=std::array<T,5>;\n'
    src+=core[core.index('Jet mult('):core.index('Jet normbulk(')]
    src+=tri[:tri.index('struct Batch')]
    src+=r'''
int main(){
 std::cout<<std::setprecision(18);
 for(int n:{6,10,15}){
    auto g=gridbulk(n,1);
    for(int d:{0,1,3})for(int s=0;s<n;s++){
        Jet a{};
        for(auto&x:g)a=plus(a,scale(x.J[d][4],powl(x.s,s-d)));
        std::cout<<n<<" "<<d<<" "<<s<<" ";
        for(auto v:a)std::cout<<v<<" ";
        std::cout<<"\n";
    }
 }
 for(double r:{1e-10,.001,.4,.7,.974,.976,.99999999,1.}){
    Jet small{1},large{1},w[3];
    for(int j=1;j<5;j++)small[j]=small[j-1]*std::log(r)/j;
    triangleWeights(r,small,large,w);
    for(int q=0;q<3;q++){
        std::cout<<0<<" "<<q<<" "<<r<<" ";
        for(auto v:w[q])std::cout<<v<<" ";
        std::cout<<"\n";
    }
 }
}
'''
    source=folder/'verify.cpp'
    source.write_text(src,encoding='utf-8')
    exe=folder/'verify.exe'
    subprocess.run(['g++','-std=c++17','-O2','-Isrc',str(source),'-o',str(exe)],cwd=root,check=True)
    lines=subprocess.check_output([str(exe)],text=True).splitlines()
    b=mp.mpf(0)
    card={0:b,1:b,3:b}
    gpl={}
    for line in lines:
        n,d,x,*v=line.split()
        n,d=int(n),int(d)
        if n:
            e=int(x)+1-d
            if not e:ref=[mp.mpf('.25'),0,0,0,0]
            else:ref=[0]*int(d!=0)+[mp.mpf(-4)**k/e**(k+1)for k in range(5)]
            card[d]=max(card[d],*(abs(mp.mpf(t)-u)/(1+abs(u))for t,u in zip(v,ref)))
        else:
            # Cauchy on the independent analytic beta integral b/(d+1) 2F1.
            r=mp.mpf(x)
            z=[mp.mpf('0.05')*mp.expjpi(mp.mpf(j)/12)for j in range(24)]
            h=[u/(d+1)*mp.hyp2f1(1-u,1+d,2+d,1-r) for u in z]
            ref=[mp.fsum(a/u**k for a,u in zip(h,z)).real/24 for k in range(5)]
            gpl[x]=max(gpl.get(x,b),*(abs(mp.mpf(t)-u)/(1+abs(u))for t,u in zip(v,ref)))
    return dict(cardinal_scaled_deviations={k:float(v)for k,v in card.items()},
                triangle_scaled_deviations={k:float(v)for k,v in gpl.items()})
if __name__=='__main__':
    with mp.workdps(42):
        report=check()
    print(report)
    assert max(report['triangle_scaled_deviations'].values())<1e-9
    assert max(report['cardinal_scaled_deviations'].values())<1e-5
    (root/'results'/'v20vvbulk_local.json').write_text(json.dumps(report,indent=2)+'\n',encoding='utf-8')
