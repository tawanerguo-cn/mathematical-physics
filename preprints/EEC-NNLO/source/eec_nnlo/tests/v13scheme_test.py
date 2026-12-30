"""三体有限转换快速回归。"""
from pathlib import Path
import sys
root=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(root/'src'),str(root/'build/lib')]
import v13scheme as v
from mpmath import mp

with mp.workdps(54):
    data=v.load('v13scheme')
    assert data['colors']==list(v.cols)
    assert v.exact()==data['exact']
    assert data['exact']['insertion_poles']==[['0']*6]*4
    assert data['exact']['compact_minus_insertion']==['0']*6
    assert max(q['max_abs_error'] for q in v.local())<1e-42
    assert v.moment()['delta']==data['Fff_moment']['delta']
    rows=data['points']
    assert set(rows)==set((root/'data/nine_z.txt').read_text().split())
    for az,row in rows.items():
        assert row['full_C'] is None
        assert max(row['max_scaled'],row['max_scaled_R'],row['grid_scaled'])<2e-12
        for a,b,c in zip(row['reference_antenna'],row['v12_minimal'],row['delta']):
            assert abs(a-b-c)<2e-12*(1+abs(c))
        q=row['Fff']
        assert abs(q['minimal_remainder_from_bubble']-q['antenna_remainder_inferred']-row['delta'][-1])<2e-9*(1+abs(row['delta'][-1]))
    # 折叠映射和整体符号不能只从两套同构数表验证。
    probe=v.angle('0.5',48,42)
    assert max(abs(a-b)/(1+abs(a))for a,b in zip(probe,rows['0.5']['reference_delta']))<mp.mpf('1e-12')
    assert abs(v.combine(probe)-mp.mpf('581.5864146071303'))<mp.mpf('1e-9')
    for t in (0,1):
        try:
            v.angle(t)
        except ValueError:
            pass
        else:
            raise AssertionError('开角测试错误地允许了端点')
print('六色有限转换、九角参照、一圈硬部和 Fff 精确矩通过')
