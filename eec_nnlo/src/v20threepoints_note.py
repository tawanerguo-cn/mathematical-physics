"""Render the current three-point report; all values derive from the archived cuts."""
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]

def cell(v):return '—'if v is None else f'{v:.0f}'
def write_note(out):
    pts=list(out['points'].values())
    p=[r"""# NNLO 开角谱的三点装配

取有序对、\(z=(1-\cos\theta)/2,\ a_s=\alpha_s(Q)/(2\pi)\)。各表给出 \(d\sigma/dz\) 中 \(a_s^3\) 的系数，未乘耦合，未加端点分布。以下是七种颜色各自产生的有限数值近似。总和存在较大的颜色抵消，表中的取位只供比较。[逐项输入和偏差](../results/v20threepoints.json) 与 [CSV 表](../results/v20threepoints.csv) 额外保留计算位，以便检查加法。

## 逐色结果

记 \(F=C_F,A=C_A,f=T_F n_f\)。S 去掉了矢量电荷因子 \(\kappa\)。在 SU(3) 和五个轻味下，非单态的六个权重为 \(64/27,16/3,12,40/9,10,25/3\)。电磁流再加 \(40S/99\)，对应 \((\sum e_i)^2/\sum e_i^2=1/11\)。当电荷之和为零时取 \(\kappa=0\)，仍保留六项非单态。

| 归一 | z | FFF | FFA | FAA | FFf | FAf | Fff | S |
|---|---:|---:|---:|---:|---:|---:|---:|---:|"""]
    for name in ('Born','total'):
        for x in pts:
            d=x[name]['stripped']
            p.append(f"| {name} | {x['z']} | {d['FFF']:.1f} | {d['FFA']:.0f} | {d['FAA']:.0f} | {d['FFf']:.2f} | {d['FAf']:.1f} | {d['Fff']:.6f} | {d['S']:.4f} |")
    p.append(r"""
展开总截面与 Born 截面的比值 \(1+r_1a_s+r_2a_s^2+\cdots\)。记 A、B、C 为已经乘颜色的 Born 归一前三阶，则
\[
 \overline C=C-r_1B-(r_2-r_1^2)A,\qquad r_1=2,\quad r_2=5.636921636439\ldots
\]
令 \(a_1=A/C_F\)，\(b_{FF},b_{FA},b_{Ff}\) 是 [NLO](../src/nlo.py) 的三个剥色系数。上表从 Born 转到 total 时，只有 FFF、FFA、FFf 分别减去
\[
 \frac32 b_{FF}-\frac{21}8a_1,\qquad
 \frac32 b_{FA}+\left(\frac{123}8-11\zeta_3\right)a_1,\qquad
 \frac32 b_{Ff}+\left(4\zeta_3-\frac{11}2\right)a_1 .
\]
[装配代码](../src/v20threepoints.py) 另用低阶整谱和包容截面检查两种转换一致。

| z | 非单态 Born | 电磁 Born | 非单态 total | 电磁 total | 两种归一之差 | 单态加数 |
|---:|---:|---:|---:|---:|---:|---:|""")
    for x in pts:
        b,t=x['Born'],x['total']
        p.append(f"| {x['z']} | {b['non_singlet']:.1f} | {b['EM']:.1f} | {t['non_singlet']:.1f} | {t['EM']:.1f} | {x['lower']['Born_minus_total']:.2f} | {b['weighted']['S']:.4f} |")
    p.append(r"""
## 何处仍受数值精度限制

下表仅对 FFA 和 FAA 的抽样波动乘回 SU(3) 权重。两列的标准误只来自五体随机化序列，同一组数据没有当成独立重复。基准表在两个侧角的 Qpair 两色共用 16 个随机化样本，故合并方差保留两倍加权均值协方差。不同的 B 样本和中点两色逐批核对了种子互异。另列各色标准误绝对值之和作为量级参考。换入新表若没有可核对的配对样本，不填协方差合并列。FFF、FAf、S 的最后三列均为剥色量。

| z | FFA 抽样 | FAA 抽样 | 两色合并 | 线性相加 | FFF 交换抽样 | FAf 最后两档差 | S 五体抽样 |
|---:|---:|---:|---:|---:|---:|---:|---:|""")
    for x in pts:
        d=x['diagnostics'];q=x['sampling']
        p.append(f"| {x['z']} | {cell(q.get('FFA'))} | {cell(q.get('FAA'))} | {cell(q.get('FFA_FAA_scramble_se'))} | {cell(q.get('linear_scale'))} | {d['FFF']['exchange_scramble_se']:.2g} | {d['FAf']['last_grid_delta']:+.3g} | {d['S']['RR_se']:.2g} |")
    for x in pts:
        d=x['sampling']
        if 'profile_NS'in d:
            a=d['profile_NS']
            p.append(f"\n在 z={x['z']} 仅把 FFA、FAA 的五体 B、Qpair 换为各自 main 与 other 两批，得到非单态 Born {a['main']:.0f} 和 {a['other']:.0f}。若只将 B 退回前半样本，两色一并替换后为 {d['prefix_NS']:.0f}。")
    p.append(r"""
这些数不覆盖罕见事件、精度损失、积分网格偏差和残余极点。侧角四体 FFA、FAA 只有较低阶网格。固定其他项时，某个剥色数若变化一单位，SU(3) 总和在 FFA 上变化 \(16/3\)，在 FAA 上变化 12。不能把上表的抽样波动当作总误差，也不能仅由总和反推某一颜色有错。

## 与外部计算的同定义比较

[比较器](../src/v20threepoints_ref.py) 不改动任何物理输入。下表统一为 Born、\(dz\)、\(a_s^3\)。外部资料没有可核对的电荷拆分，主差值取非单态减参考。电磁结果减参考只需再加归一化表中的单态加数。

| z | 非单态 | AF | 减 AF | 1708 图估计 | 减 1708 | 1603 假定 Born | 1603 假定 total 后转 Born |
|---:|---:|---:|---:|---:|---:|---:|---:|""")
    for x in pts:
        r=x['references'];a=r['AF'];g=r['Fig1708_v7']
        p.append(f"| {x['z']} | {x['Born']['non_singlet']:.0f} | {a['Born']:.0f} | {a['NS_minus_ref']:+.0f} | {g['Born']:.0f} | {g['NS_minus_ref']:+.0f} | {r['Fig1603_if_Born']['Born']:.0f} | {r['Fig1603_if_total']['Born']:.0f} |")
    p.append(r"""
[AF 式 (70)](https://arxiv.org/abs/2403.04077) 的有限项是拟合值。把它与相同归一的背对背奇异项相加，再用 \(8\,{\tt af\_weighted}(z)/[2z(1-z)]\) 复核，已包含 \(\alpha_s/\pi\) 转为 \(a_s\) 的因子 8。最后加回低阶归一差。[原实现](../src/reference_fit.py) 的 \(0.01\) 至 \(0.98\) 范围覆盖三个点。

[1708 图 1](https://arxiv.org/abs/1708.04093v2) 的 [96 箱读数](../results/reference_1708_digitized.csv) 是每弧度的截面。直接从相邻微扰阶的图线差求 \(\bar C_b=\Delta\chi\,(Y_{\rm NNLO}-Y_{\rm NLO})/(\Delta z\,a_s^3)\)，其中 \(\alpha_s=0.118\)。用同箱的解析 A、B 平均转为 Born 并复核已存表。图只给箱均值。为得到角点比较量，沿用 [v7 的箱内假设](v7ref.md)，令 \(P(z)\) 为两端领先幂之和，取 \(C_b+P(z)-\langle P\rangle_b\)，即保持剩余部分在箱内为常数。箱界保留两侧值，汇总表只对两侧比较量等权平均。下表同时列出不作箱内变化时的值。图线的位移灵敏度不包含原始数值积分误差。

| z | 箱下界 | 箱上界 | 总截面箱均 | Born 箱均 | 箱内变化 | 角点估计 |
|---:|---:|---:|---:|---:|---:|---:|""")
    for x in pts:
        for r in x['references']['Fig1708_bins']:
            p.append(f"| {x['z']} | {r['z_lo']:.5f} | {r['z_hi']:.5f} | {r['C_total_bin']:.1f} | {r['C_Born_bin']:.1f} | {r['LP_minus_bin']:+.1f} | {r['Born_v7']:.1f} |")
    mid=pts[1]['references']['Fig1708_bins']
    p.append(f"\n中点两侧的角点估计相隔 {abs(mid[1]['Born_v7']-mid[0]['Born_v7']):.0f}，箱内变化远小于这个跳变。单侧与本次结果接近不能验证中点精度。")
    for tag,label in [('AF','AF 拟合'),('Fig1708_v7','1708 图')]:
        x=max(pts,key=lambda q:abs(q['references'][tag]['NS_minus_ref']))
        r=x['references'][tag]['NS_minus_ref']
        p.append(f"与 {label} 绝对差最大的点在 z={x['z']}，非单态减参考为 {r:+.0f}。")
    p.append('')
    p.append(r"""[1603 图 6](https://arxiv.org/abs/1603.08927v1) 存档读数带权 \(2z(1-z)\)，先在带权密度上应用上述箱内假设，除回点权重。原始归一存在歧义，故列出两种读法。三组外部数据各有局限，未用于调整任何颜色系数。v7 的新 [NNLOJET 分箱](../results/v7ref_bins.csv) 对应事件形状 C 参数。其第一矩可检验 EEC 的全角积分，不能作为这三个角点的测量值。
 
## 复算和更新

""")
    source=out['FFA_FAA_source']
    ref=f"[{source}](../results/{source})" if (ROOT/'results'/source).exists() else source
    p.append(f"本次 FFA、FAA 引用 {ref}。")
    p.append(r"""FFF、FAf、Fff 分别取 [纯色表](../results/v20pure_three.json)、[非阿贝尔含味表](../results/v20na_three.json) 和 [最高味数表](../results/v20hardff_raw.json)。FFf 中点取 [高阶和](../results/v20ab_half.json)，两侧取 [左](../results/v20ab_any_1_4_0.json)、[右](../results/v20ab_any_3_4_0.json) 的完整有限和，anglecheck 文件只检验局部图。S 在 0.5、0.75 取[原始总装](../results/v20sing_total.json) 的 high，在 0.25 用 [单独计算](../results/v20threepoints_s.json)。它沿用 level 3 的非五体项，五体剩余按 0.75 的规模取 8 个独立随机化、每个 \(2^{17}\) 个形状点和 40 个径向节点。低档和半样本差另存。归一转换和各项来源可在 JSON 逐条核对。

~~~powershell
$env:PYTHONPATH="$PWD\build\lib;$PWD\src"
$env:OPENBLAS_NUM_THREADS=1
$env:OMP_NUM_THREADS=1
python src/v20threepoints_s.py
python src/v20threepoints.py
python tests/v20threepoints_check.py
~~~

第一条 Python 命令仅在缺少对应结果时补算。[回归检验](../results/v20threepoints_check.json) 独立用 92 阶 Gauss 法核对了左侧单态的 GP 项，也从每个随机化样本重新计算其五体部分的标准误。若 FFA、FAA 有独立的新总表，可运行
~~~powershell
python src/v20threepoints.py --np-file updated.json
~~~
文件可放在 results 或用绝对路径。JSON 的 points 为六行，每行包含 z、color、result。result.total 必填，指剥色 Born 有限项。可选字段为 scramble_se、H3、H4、H5 等。替换后会重算本页、CSV 与 JSON。完全替换两色时，如果新表没有可复核的配对种子，脚本保留各色波动并空出两色合并列。

~~~python
from v20threepoints import evaluate, point
print(evaluate('1/2', normalization='total', charge_ratio=0))
print(point('3/4')['Born']['stripped'])
~~~
""")
    (ROOT/'derivations/v20threepoints.md').write_text('\n'.join(p).strip()+'\n',encoding='utf8')
