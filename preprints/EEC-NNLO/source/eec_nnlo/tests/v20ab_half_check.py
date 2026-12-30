"""High-precision node checks of all real sectors and independent pole targets."""
import json,math
from v20ab_pptensor import compare as primary
from v20ab_fastps import compare as mixed
from v20ab_sstotal import verify as secondary
from v20ab_half import RESULTS,assemble
from v20ab_residue_check import gp,mixed as residues
def test():
    d=assemble()
    raw=dict(primary=primary(),SS=secondary(),PS=mixed())
    assert max(r[0] for r in raw.values())<5e-10
    assert abs(d['FFf']-d['FFf_alt'])<2e-6
    assert max(abs(x) for x in d['pole_differences'])<1e-9
    out=dict(primary_charts=36,primary_log_shifts=True,PS_charts=134,PS_log_shifts=True,
             SS_charts=40,SS_log_shifts=False,scaled_node_maxima=raw,
             exact_GP_residues=gp(),exact_mixed_residues=residues(),
             sum_abs_block_changes=d['sum_abs_block_changes'],pole_differences=d['pole_differences'])
    (RESULTS/'v20ab_half_check.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n',encoding='utf-8')
if __name__=='__main__':test()
