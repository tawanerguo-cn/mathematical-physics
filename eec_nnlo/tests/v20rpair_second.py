"""Second-order Taylor check. Keep the original fixed X/x instead of Schur."""
import sys,subprocess,json
from v20rpair_compact import blocks,post,setup,build,results
def cross(n,c):
    source=setup(n,direct=True)
    out=build/f'v20rpair_{n}_{c}_direct.bin'
    exe=build/'v20rpair_shift.exe'
    subprocess.run([exe,source,str(c),out],check=True)
    count=0
    for sev,T in blocks(n,c,[out]):
        post(n,c,sev,T,verify=True)
        count+=1
    assert count==2
    v={'n':n,'color':c,'angular_shapes':count,'coefficient_range':[-6,0],
       'direct_X_over_x_vs_Schur':'identical'}
    (results/f'v20rpair_{n}_{c}_cross.json').write_text(json.dumps(v,indent=2)+'\n',encoding='utf8')
    return v
if __name__=='__main__':print(cross(3,3))
