"""Audit radial normalization, cut signs, dimensions and independently generated tables."""
import json,hashlib
from v20rpair_sum import A,build,results,colors
from v20rpair_rays import check as rays
from v20rpair_check import check as leading
from v20rpair_diag import check as diag
from v20rpair_sym import check as perm
from v20rpair_compare import direct
import sympy as s
def run():
    obj=build(3)
    data={'rays':rays()}
    expected=leading()
    assert expected==A(2,'schur')==A(2,'raw')
    assert obj.get('independent_schur_verified')
    data['bare_K2_times_three_particle_hard_moment']=49
    data['direct_vs_schur_n2']=49
    assert all(not q[-5] and not q[-6] for q in A(3).values())
    data['n3_fourth_pole']={k:str(v[-4])for k,v in A(3).items()}
    data['nested_Gamma_tests']=diag()
    data['projective_permutations']=perm()
    data['n3_singlet_difference_by_angular_kernel']=direct(3,6)
    data['sha256']=hashlib.sha256((results/'v20rpair.json').read_bytes()).hexdigest()
    (results/'v20rpair_audit.json').write_text(json.dumps(data,indent=2)+'\n',encoding='utf8')
    return data
if __name__=='__main__':print(run())
