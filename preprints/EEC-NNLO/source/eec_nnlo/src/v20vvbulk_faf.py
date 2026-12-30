"""Specialize the 4 two-scale FAf rows and refine their cancellation-sensitive finite part."""
from v20vvbulk_tri import *
from v20vvbulk_build import rules
from v20vvbulk_cube_build import polyemit
from v20vvbulk_run import read as readjson
import subprocess,hashlib
where=root/'build/v20vvbulk_faf'
exe=where/'faf.exe'
def specialize():
    where.mkdir(exist_ok=True,parents=True)
    source=root/'src'
    data={k:v for k,v in readtri().items()if k[0]=='FAf'}
    assert len(data)==142 and all(k[1]==2 for k in data)
    table=triseries(data,2)
    assert all(c in (4,10) for w in table.values()for c,j in w)
    rows={e:{(c//6)*5+j:q for(c,j),q in w.items()}for e,w in table.items()}
    # Match the legacy all-color Mellin axes, including conservative poles.
    # Narrow power counting alone changes the finite truncation on regular axes.
    specs=[r for r in rules(readtri(),True)[0]if r[4]==0]
    assert len(specs)==192
    maps=triorient(2)
    lines=['int perms[][10]={'+','.join('{'+','.join(map(str,o))+'}'for o in maps)+'};',
           'struct Rule{int ax,ay,ap,dx,dy,dp,bx,by,bp;}; Rule rr[5][2][3][12][2]{};','void setrules(){']
    for i,j,k,r,h,params in specs:
        lines.append(f'rr[{i}][{j}][{k}][{r}][{h}]='+'{'+','.join(map(str,params))+'};')
    lines+=['}','using W=Wide;','void kernel3(const Wide*e,WideResult&dst){}',
            'void kernel2(const Wide*e,WideResult&dst){W out[10]{};const W one=e[0]/e[0];',polyemit(rows),
            'for(int j=0;j<5;j++){dst[4][j]=out[j];dst[10][j]=out[5+j];}}']
    (where/'tri.hpp').write_text('\n'.join(lines)+'\n',encoding='utf-8')
    s=(source/'v20vvbulk_tri.hpp').read_text(encoding='utf-8')
    s=s.replace('for(int q=0;q<3;q++)','for(int q=0;q<2;q++)').replace('Jet g[3];','Jet g[3]{};')
    s=s.replace('for(int i=0;i<5;i++)','for(int i=4;i<5;i++)').replace('h<(side?2:3)','h<2')
    (where/'faftri.hpp').write_text(s,encoding='utf-8')
    old=(source/'v20four.cpp').read_text(encoding='utf-8')
    geo=old[old.index('struct Image'):old.index('inline void kernel')]
    (where/'geometry.hpp').write_text(geo,encoding='utf-8')
    main=(source/'v20vvbulk.cpp').read_text(encoding='utf-8')
    main=main.replace('v20vvbulk_tri.hpp','faftri.hpp').replace('for(int side=0;side<2;side++)','for(int side=0;side<1;side++)')
    (where/'main.cpp').write_text(main,encoding='utf-8')
    subprocess.run(['g++','-std=c++17','-O2','-march=native','-fno-math-errno','-DBULKTRI','-Isrc',
                    str(where/'main.cpp'),'-o',str(exe)],cwd=root,check=True)
def evaluate(z,n=21,special=15,split=.25,face=2.e-11):
    if not(0<float(z)<1 and 3<=n<=48 and 3<=special<=40 and 0<split<1 and 0<face<.001):
        raise ValueError
    if not exe.exists():specialize()
    v=subprocess.run([str(exe),str(z),str(n),'2',str(split),'0',str(special),str(face)],
                     text=True,capture_output=True,check=True)
    arr=np.fromstring(v.stdout,sep=' ').reshape(6,5)
    assert np.isfinite(arr).all()and not np.any(arr[:4])and not np.any(arr[5])
    return arr[4]
def refine(z,args,check):
    if str(z)=='0.75':
        ref=np.array(readjson('v20vvbulk_refine_075')['high'][4])
    elif str(z)=='0.5':
        ref=np.array(readjson('v20vvbulk_refine')['high'][4])
    else:
        ref=np.array(readjson('v20vvbulk_tri_angles')['points'][str(z)]['high'][4])
    target=root/'results'/('v20vvbulk_faf_'+z.replace('.','')+'.json')
    out=dict(scope='Four two-scale FAf rows only. No other topologies included.',z=z,prior=ref.tolist(),levels=[])
    for j,cfg in enumerate(args):
        start=time.time();v=evaluate(z,*cfg)
        if not j and check:assert np.allclose(v,ref,rtol=1.e-7,atol=5.e-6),(v,ref)
        row=dict(config=cfg,seconds=time.time()-start,value=v.tolist(),delta=(v-ref).tolist())
        print(z,cfg,row['seconds'],v,v-ref,flush=True)
        out['levels'].append(row);ref=v
        target.write_text(json.dumps(out,indent=2)+'\n',encoding='utf-8')
    return out
if __name__=='__main__':
    specialize()
    refine('0.75',[(17,14,.25,2.e-11),(21,15,.25,2.e-11)],True)
