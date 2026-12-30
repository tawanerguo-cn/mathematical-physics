"""Reader-facing tables emitted from the nine-angle archive."""
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]

def show(x,n=4):
    if x is None:return '—'
    return format(float(x),f'.{n}g').replace('-', '−')

def note(d):
    rows=d['points']
    assert not d['provisional']and d['complete']
    text=[r"""# 九个开角的数值合表

表中取 \(a=\alpha_s(Q)/(2\pi)\)，给出有序 EEC 的 \(a^3\) 系数，角密度为 \(d\Sigma/dz\)，不含端点接触项。所有数字均为各粒子数贡献实算后相加的结果。机器读数和来源可查 [JSON](../results/v20nine.json) 与 [CSV](../results/v20nine.csv)。

## 颜色系数

这里的颜色列已除去各自的颜色因子，分母取 Born 截面。大数抵消时，应从原始表重组总和，不能用下表的舍入值回算。

| \(z\) | FFF | FFA | FAA | FFf | FAf | Fff | S |
|---:|---:|---:|---:|---:|---:|---:|---:|"""]
    def line(key,values,digits=4):
        text.append('| '+key+' | '+' | '.join(show(x,digits)for x in values)+' |')
    for key,r in rows.items():
        line(key,[r['Born']['stripped'][c]for c in d['color_order']])
    text.append(r"""
在 \(N_c=3,n_f=5\) 时，前六列依次乘
\((64/27,16/3,12,40/9,10,25/3)\) 后相加即得非单态 NS。再加
\(40S/99\) 得五味电磁流 EM，对应 \((\sum q_i)^2/\sum q_i^2=1/11\)。
令 \(\sigma_{\rm tot}/\sigma_0=1+a R_1+a^2R_2+\cdots\)，低阶 Born 系数为 \(A,B\)，则

\[
 C_{\rm tot}=C_{\rm Born}-R_1 B-(R_2-R_1^2)A,\qquad
 R_1=2,\quad R_2=5.636921636439109\ldots
\]

两种归一的 EM 与 NS 差相同。下表另列 [AF 拟合](../src/reference_fit.py) 和 [1708 图 1 读数](../results/reference_1708_digitized.json) 从分箱换算的 v7 点值，供核对量级。两列参考都取 Born 归一。图中的电荷约定和箱内形状均会影响比较。AF 在 \(z=0.99\) 超出适用区间，保留空栏。

| \(z\) | Born NS | Born EM | total NS | total EM | EM 减 NS | AF | 1708 v7 |
|---:|---:|---:|---:|---:|---:|---:|---:|""")
    for key,r in rows.items():
        b,t,f=r['Born'],r['total'],r['references']
        line(key,[b['non_singlet'],b['EM'],t['non_singlet'],t['EM'],b['weighted']['S'],
                  f['AF']['Born']if f['AF']else None,f['Fig1708_v7']['Born']])
    if d.get('weighted_three_covariance'):
        text.append(r"""
### 与独立读数的差值

下表的差值是 Born NS 减参考。三色标准误只涵盖加权 FFF、FFA、FAA 的随机积分部分。计算时保留同味交换和跨角重复使用的扰码，不把三色视作独立测量。FAf 另列其加权网格诊断量。最后一列比较由分箱推得点值的三种方法，取平箱或对数几率密度近似与 v7 换算之差的较大绝对值。三项诊断来源不同，不能相加解释为置信区间。

| \(z\) | NS 减 AF | NS 减 1708 v7 | 三色标准误 | FAf 诊断 | 箱形变化 |
|---:|---:|---:|---:|---:|---:|""")
        for key,r in rows.items():
            f=r['references'];g=f['Fig1708_v7']
            shape=max(abs(f[k]['Born']-g['Born'])for k in ('Fig1708_logit','Fig1708_flat'))
            a=r['diagnostics']['FAf'].get('diagnostic_scale')
            line(key,[f['AF']['NS_minus_ref']if f['AF']else None,g['NS_minus_ref'],
                   r['weighted_three_scramble_se'],10*a if a is not None else None,shape],4)
        x=rows['0.25'];f=x['references']
        text.append('\n在 \\(z=1/4\\) 处，NS 减 AF 为 '+show(f['AF']['NS_minus_ref'],3)+'，减 1708 v7 为 '+
             show(f['Fig1708_v7']['NS_minus_ref'],3)+'。与这两项相比，三色扰码标准误约为 '+
             show(x['weighted_three_scramble_se'],3)+'。这处差异需要结合独立的确定性积分和参考数据继续核查。')
        f=rows['0.5']['references']
        if f['Fig1708_adjacent_gap']is not None:
            a,b=f['Fig1708_bins']
            text.append('\n在 \\(z=1/2\\) 处，角点恰好落在箱界。左右两箱的 v7 估计分别为 '+
                show(a['Born_v7'],5)+' 和 '+show(b['Born_v7'],5)+'，上表使用两者均值。两侧相差 '+
                show(f['Fig1708_adjacent_gap'],4)+'，远大于箱形变化。仅凭中点均值接近不足以验证计算精度。')
    if all(r.get('three_grid_diagnostics')for r in rows.values()):
        text.append(r"""
### 三色确定性积分和五体抽样

前三色的四体网格变化乘各自颜色因子，按绝对值相加。中间三点的 FFF 来源合报网格变化，FAA 未拆出面变化，所以面栏仅涵盖可查的部分。若使用独立的五体颜色组合 \(L=FFF+2FFA+4FAA\)，下表还列加权后改变调节尺度产生的位移，以及原尺度和主尺度下该组合的随机标准误。两种尺度共享样本，位移只用于检查有限取样的稳定性。

| \(z\) | 四体网格 | 另报的面变化 | 尺度位移 | 原尺度标准误 | 主尺度标准误 |
|---:|---:|---:|---:|---:|---:|""")
        for key,r in rows.items():
            q=r['three_grid_diagnostics']
            line(key,[q.get(k)for k in ('H4_weighted_cell_l1','H4_weighted_face_l1',
                'LC_raw_to_primary_NS','LC_raw_scramble_se_NS','LC_scramble_se_NS')])
        r=rows['0.99'];p=r['direct_pair'];q=p['diagnostics']['FAA']
        if 'LC_H5'in r['diagnostics']['FAA']:
            t=r['diagnostics']['FAA'];diff=p['H5_comparison']['FAA']
            text.append('\n在 \\(z=0.99\\) 处，直接路径的 FAA 五体结果为 '+show(q['H5'],6)+
                '，批间标准误为 '+show(q['scramble_se'])+'，两种参考权的均值相差 '+show(abs(q['profile_gap']))+
                '。独立颜色组合反推的五体结果为 '+show(t['H5'],6)+'，标准误为 '+show(t['sem'])+
                '，与直接路径相差 '+show(diff['matched_minus_direct'])+'。这些数值比较只涉及五体，均未加四体网格变化。')
    for key,r in rows.items():
        if 'FAf_H4_update'not in r:continue
        x=r['H4_trace_Born_NS'];v=r['diagnostics']['FAf']
        text.append(r"""
### 背对背区域的 FAf 四体积分

在 \(z=0.99\) 处，[原含味计算](../results/v20nine_FAf.json) 中，四体逐分区的绝对变化和超过 2000。这里保留原三体和五体项，四体改用两端加密的[独立三味核计算](../results/v20ninepair_fgrid.json)。新旧网格使用同一套振幅和减法公式。下表另列同一积分中 Fff 相对其解析四体值的差，作为数值检查。

| \(n\) | \(m\) | FAf 的 \(H_4\) | Fff 差值 | FAf 精度抽查变化和 |
|---:|---:|---:|---:|---:|""")
        for q in v['H4_checks']:
            n,m=q['orders']
            line(str(n),[m,q['H4'],q['Fff_minus_independent'],q['precision_change_l1']],7)
        text.append('\n首档与六色稀疏核使用相同网格，两者的 FAf 逐区绝对差和为 '+
            show(v['H4_baseline_l1'])+'。末两档的逐区绝对变化和为 '+show(v['H4_cell_variation'])+
            '，有限面的变化和为 '+show(v['H4_face_variation'])+'。旧四体值为 '+show(v['H4_at_source'],7)+
            '，先保持前三色的四体网格不变，仅替换这一项使 Born NS 从 '+show(x['original'],6)+' 变为 '+show(x['after_FAf'],6)+
            '。该点的 FAf 诊断量同时计入五体分量变化、四体的网格与精度抽查变化，并与改变调节尺度的变化取较大值。')
    for key,r in rows.items():
        if 'pair_H4_update'not in r:continue
        q=r['pair_H4_update']
        text.append(r"""
### 背对背区域的 FFA 和 FAA 四体积分

在 \(z=0.99\) 的原网格中，FFA、FAA 的主要变化出现在第 2、3、4 区。下表仅更换这三区，保留其余三区的 \(n=10,m=7\) 结果以及同一套 64 阶有限面。首档只改变方位角阶数。每一行与上一档比较，首行的对照为原网格。净变化与绝对变化均按 \(16/3,12\) 加权，后者先对每区每色取绝对值。

| \(n\) | \(m\) | FFA 的 \(H_4\) | FAA 的 \(H_4\) | 净变化 | 绝对变化 |
|---:|---:|---:|---:|---:|---:|""")
        for t in q['trials']:
            n,m=t['order']
            line(str(n),[m,*t['H4'][1:],t['weighted_step'],t['weighted_l1']],7)
        ult='采用末档'if q['accepted']else'保留原网格'
        text.append('\n计入未更新三区先前两档的变化后，绝对变化和从 '+show(q['base_weighted_l1'])+
           ' 变为 '+show(q['weighted_l1'])+'。按[内部数值检查](../src/v20ninepair_select.py)'+ult+
           '。这两色四体改动对本表的 NS 位移为 '+show(q['applied_change'])+
           '，最终 Born NS 为 '+show(r['Born']['non_singlet'],6)+
           '。下表主值与直接路径的差同时包括该位移和五体计算路径的变化。[分区记录](../results/v20ninepair_pgrid.json)保留了同网格 FFF 对照和原始振幅程序的多点复核。')
    text.append(r"""
## 两种计算的比较

直接路径指 [中间三点](v20np5b.md) 和 [外侧六点](v20ninepair.md) 的单对面与双差计算。表中差值取主值减直接路径的同色结果。若主值本来就采用直接路径，该项留空。两路可共享三体、四体或部分五体输入，差值不能当作两个独立测量的波动。

| \(z\) | FFA 主来源 | ΔFFA | FAA 主来源 | ΔFAA | ΔNS |
|---:|:---|---:|:---|---:|---:|""")
    for key,r in rows.items():
        q=r['direct_pair'];delta=q['primary_minus_direct'];s=r['sources']
        def fmt(c):
            return '—' if s[c]in ('v20nine_pair','v20threepoints') else show(delta[c])
        text.append(f"| {key} | {s['FFA']} | {fmt('FFA')} | {s['FAA']} | {fmt('FAA')} | {show(q['NS_shift'])} |")
    if 'exchange_covariance'in d:
        text.append(r"""
### 同味交换的边界项

角流会改变软与三共线径向变量的标度。对于明确拆出交换项的通道，取三个胶子的五体项加上[已补偿的交换项](../results/v20cmex_nine.json)。程序逐点比对来源中的交换项属于旧值还是新值，并按当前两项直接相加。直接双色路径已经在同一积分内处理同味贡献，不另加这项补偿。下面列的是交换子项的新值减旧值，仅用于追溯。

| \(z\) | ΔFFF | ΔFFA | ΔFAA |
|---:|---:|---:|---:|""")
        for key,r in rows.items():line(key,r['exchange_update']['exchange']['shift'])
    text.append(r"""
若以独立的 \(H_{5,L}=H_{5,FFF}+2H_{5,FFA}+4H_{5,FAA}\) 反推 FAA，三色五体在总和中的贡献恰为

\[
 -\frac{17}{27}H_{5,FFF}-\frac23H_{5,FFA}+3H_{5,L}.
\]

因此误差传播使用上式系数。中间三点的同味交换项按共同扰码实算协方差。记 FFF、FFA 的随机均值估计为 \(X,Y\)，若 \(H_{5,L}\) 与两者独立，则
\(\operatorname{Cov}(Y,H_{5,FAA})=-\operatorname{Var}(Y)/2-\operatorname{Cov}(X,Y)/4\)。合表程序核对每个角的交换恒等式，并分别在颜色基和 \(L\) 的基底下计算传播误差。

## 外侧六角的稳定性

这里列直接路径的批间均值标准误、FAA 前后两批之差、FAA 双差的最大单节点贡献，以及最后两档四体 FAA 逐区绝对变化和。最大单节点贡献保留符号。极点栏取两个颜色、两类五体积分共十二个残差中最大的绝对值除各自的扰码标准误，先各自标准化再取最大。它们共享取样，不能用单个高斯变量解释这个最大值。

| \(z\) | FFA 标准误 | FAA 标准误 | FAA 批差 | FAA 峰值 | FAA 四体变化 | 极点比 |
|---:|---:|---:|---:|---:|---:|---:|""")
    for key,r in rows.items():
        if 'H4_checks'not in r['direct_pair']:continue
        a=r['direct_pair']['diagnostics']
        v=a['FAA']
        mx=max(abs(t/s)for b in a.values()for k in ('Q','B')for t,s in zip(b[k+'_residual'],b[k+'_residual_se'])if s)
        line(key,[a['FFA']['scramble_se'],v['scramble_se'],v['double_batch_gap'],
                  v['B_diagnostic']['max_point_full_mean'],v.get('H4_cell_change'),mx],3)
    text.append(r"""
批间标准误没有计入尾部漏采、网格偏差、矩阵元收缩和输入误差。尤其靠近 \(z=1\) 时，若总和小于几个单色变化的加权量级，表中保留的符号也需要复核。JSON 中保留原始来源哈希、各档差值、参考分箱和主表与直接路径的变化。表中的有效数字只控制版面。

复算时从项目根目录运行 [合表程序](../src/v20nine.py)，再运行 [核查脚本](../tests/v20ninepair_table.py)。汇总只读取实算档案。外部曲线和 AF 拟合均在总和确定后再加入比较栏。
""")
    path=ROOT/'derivations/v20nine.md'
    path.write_text('\n'.join(text),encoding='utf8')
