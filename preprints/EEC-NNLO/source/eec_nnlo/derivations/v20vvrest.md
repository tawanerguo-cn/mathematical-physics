# 由有限差还原完整裸 RV 的 Laurent 常数

约定为开区间 \(dz\) 密度，Born 分母，\(Q=\mu\)，CDR，\(a_s=\alpha_s/(2\pi)\)，\(b=-\epsilon\)。只列 \(a_s^3\) 的系数，色序为
\[
 (F^3,F^2N,FN^2,F^2f,FNf,Ff^2,\kappa),\qquad
 F=C_F,\quad N=C_A,\quad f=T_F n_f .
\]
[九个角度](../results/v20vvrest_offsets.json) 给出 \(b^{-4},\ldots,b^0\) 的全部偏置。[半角表](../results/v20vvrest_midpoint.json) 已加有限差。[四体矩](v20vvrest_mom.md) 说明其无剩余实积分的表示和实际截断。单独的四体耦合反项尚未加到 RV，三体 VV 已含自身重整化。所有表均不含端点接触。

## 一　两条反解公式

沿用 [四个切口的极点](v20hardpole.md) 的 \(\mathcal L,G,Q,W,g_j,k,q,g,p\)。这里把负幂投影延伸一阶，必须同时保留原先做负幂表时没有使用的全维硬函数二次项、相空间四次项和四体插入常数。定义
\[
 \begin{aligned}
 A_V&=b^{-4}\mathcal L[S_v+C_v-O_v],\qquad
 A_R=b^{-4}\mathcal L[\mathrm{rr3}],\\
 I'_4&=g_1W/b^2+
 \frac{2k}{b^2}\{[F(q-g_2)+N(g-g_2)+fp]G+2F(q-g_2)Q\},\\
 U&=(11N-4f)(G+Q)/(3b).
 \end{aligned}
\]
以 \(J_{\le0}\) 表示截去所有正次幂。对前六色，[局域减除](v20virt.md)定义 \(H_4=\lim_{b\to0}[\mathrm{RV}_{\rm bare}+U+I'_4-A_V]\)，[五体减除](v20ang.md)类似。故
\[
 \boxed{\begin{aligned}
 J_{\le0}\mathrm{RV}_{\rm bare}&=J_{\le0}(A_V-I'_4-U)+H_4,\\
 J_{\le0}\mathrm{RR}_{\rm raw}&=J_{\le0}(A_R+I'_4)+H_5 .
 \end{aligned}}
\]
这是对原切口逐项反解，没有用全谱极点消去来补某一切口。未知有限差只以单位系数进入常数列。分别取完常数再相加时，移走的插入和耦合反项逐色抵消，剩余 \(A_V+A_R+\mathrm{VV}\) 的常数恰为 \(H_3\)。物理结果中只加一次 \(H_3,H_4,H_5\)。

[生成器](../src/v20vvrest_build.py) 单独展开 [rv3 和 rr3](../results/v20virt.json)，检查 \(\mathrm{rv3}=\mathrm{soft}+\mathrm{collinear}-\mathrm{overlap}\)。局域一圈硬函数只线性出现。设在 \(\epsilon\) 中先展开 \(T_3 h_i =\sum_j \epsilon^j V_{ij}\)，乘回树时把局域 \(h_i\) 的各阶一起置换为 \(\sum_{j=0}^2(-b)^j V_{ij}\)，免去人为的 \(1/T_3\) 极点。对其余项乘全维树 \(T_0-bT_1\)。再用
\[
 \exp\!\left[b\log(s_{qg}s_{\bar qg}s_{q\bar q})
      -\sum_{j=2}^{4}\frac{(-b)^j}{j}\zeta(j)\right]\pmod{b^5}
\]
恢复相空间。六个置换后调用 [VV 的 GPL 约化](v20vv.md)。[生成表](../results/v20vvrest_gpl.json.gz) 包含 45 个非空块、2771 个有理函数、296 个辅助状态，最高权五。独立求值时只需本表和公共 GPL 解释器。

[求值器](../src/v20vvrest.py) 读取 [W](../results/v20fourw.json) 至 \(b^2\)，[四体树](../results/v20four_uv.json) 至 \(b^1\)。因 \(q-g_2,g-g_2,p=O(b)\)，对插入已足够。用
\[
 [b^j]g_a^\sigma=\frac{\sigma}{j}\sum_{r=2}^j(-a)^r\zeta(r)[b^{j-r}]g_a^\sigma,\qquad
 B(1+2b,1+2b)=\frac{g_2^2}{(1+4b)g_4}
\]
产生各个率至四阶。中间量均按颜色、幂次的顺序排列。

## 二　单态如何分配

单态没有 \(A_V,A_R,U\)。对两条夸克线记 \(\mathcal Dg=g_{13}-g_{14}-g_{23}+g_{24}\)。[色关联](v11col.md)给出
\(W_S=-\int \mathcal E_z G_s\mathcal D(s^b)/16\)。
因此 \(-g_1 W_S/b^2\) 同时给出
\(G_s\mathcal D(\log s)/(16b)\)、\(G_s\mathcal D(\log^2 s)/32\) 和全维树与相空间乘单极产生的常数。这里 \(g_1=1+O(b^2)\) 且 \(\mathcal D1=0\)。与[四夸克余项](singlet_rv.md)逐项配对得到
\[
 H_{4,S}=\mathrm{box}+F_{\rm fin},\qquad
 H_{5,S}=R_P+G_P .
\]

在[单态总式](v20sing_total.md)中 \(G_P\) 已含真实投影的对数平方项与相应匹配项之和，所以把它与五体差放在一起。中点单态四夸克、双胶盒的裸常数分别为 \(0.4987179266291\) 和 \(-0.0321389322868\)。

## 三　中点结果与图表去重

[反组装程序](../src/v20vvrest_join.py) 只在有限差一栏调用 [前三色](../results/v20virt_psummary.json)、[两个单味颜色](../results/v20virt_faf.json)、[最高味幂的多对数解](v20hardff.md) 和 [单态](../results/v20sing_total.json)。同一行的两个加数来自不同层次，均保留供复核，所列小数多于实际已验证精度。

|颜色| \( [b^0]\left(A_V-I'_4-U\right)\) |所取 \(H_4\)| \( [b^0]\mathrm{RV}_{\rm bare} \) |
|---|---:|---:|---:|
|FFF| −444.607221 |−43.777148|−488.384369|
|FFA| −17629.584747 |−30.002072|−17659.586819|
|FAA| −23558.451198 |−257.391726|−23815.842924|
|FFf| 4932.208616 |77.292392|5009.501007|
|FAf| 1007.223309 |−221.913811|785.309498|
|Fff| 219.885173168 |46.842971717|266.728144885|
|S| 0.353992569 |0.112586426|0.466578994|

前五色最近两次体网格细化中，每次先对各区变化取绝对值求和，再在两次中取较大值，分别为 \(0.107,0.778,2.584,1.150,0.607\)。这些量只能说明网格稳定性。中点另用 [v20four](../results/v20four.json) 的独立四维格替换两个四体 GPL 表，偏置常数最大变化 \(0.01449\)。[单态](../results/v20sing_total.json) 最近两级的 \(\mathrm{box}+F_{\rm fin}\) 变化约 \(9.39\times10^{-7}\)。

原始 CDR 核的每一行按源表、行号、无序测量对作键。去掉无尺度项后，核验得
\[
 1667=304+679+684,\qquad 10002=1824+4074+4104 .
\]
304 行由 [v19rv.valid](../src/v19rv.py) 在原核上重建，等于 [1+3 总表](../results/v20rv_wanswer.json) 覆盖的所有行。679 行是 641 行单、双尺度及已完成的 38 行。[旧的 983 行](../results/v20vvbulk_partial_983.json) 在本页仅用于求差和核对。代码复算了这三个集合的交集、并集、图对哈希，以及三角度下 \(945-641-(1+3)\) 的残差。反组装的总 RV 已含每个图对一次。

余下 684 行按 FFF、FFA、FAA、FAf、S 分别为 128、244、254、10、48 行。在这些颜色上，graph_uncovered_684_by_difference 是反组装总谱减去旧截断的估值，保留旧截断的误差。没有逐个独立算出这 4104 对。FFf、Fff 的剩余行数为零，故对应的差列严格置零。反组装与旧图表常数的差 \(202.52,-0.001380\) 保留在 full_minus_existing_graph_control，说明前者的旧低阶盒图截断还很粗。

## 四　另外两个开角

[边上两点](../results/v20vvrest_sides.json) 使用相同的反组装。前三色直接取六阶体、十四阶面的谱矩，只做了一档，数值供量级核对。FFf、FAf 使用另行计算的含味格，Fff 使用多对数解。单态在 \(z=1/4\) 直接求两个等级的盒图和 F，在 \(z=3/4\) 取已归档的第三级。下表为裸 RV 的常数。

| \(z\) |FFF|FFA|FAA|FFf|FAf|Fff|S|
|---|---:|---:|---:|---:|---:|---:|---:|
|1/4| −573.54 |−27467.91|−37982.44|7464.45|1245.27|376.06149|0.389547|
|3/4| −995.35 |−27032.34|−35372.89|7719.86|1125.61|417.19695|0.861760|

两个角上，前三色在同节点去掉谱矩的对数校正后最大变化分别为 3.71、5.66。Fff 的六阶体估值相对解析值的带符号差分别为 \(+0.530,+0.705\)，单态最近两级之差分别为 \(+1.77\times10^{-5},-4.20\times10^{-6}\)。两侧数据精度低于中点，也没有用于拟合角函数。

## 五　证据和复算

* [直接三体对照](../tests/v20vvrest_projection.py) 共享局域投影多项式，换成 ibp_vv 的天线、泡和盒的独立实现，先逐点做 \(h=(T_3 h)/T_3\) 除法，再将全维树乘回，用双指数网格检验角积分。半角上两套三体投影与 GPL 的最大绝对差分别为 [\(1.30\times10^{-29},9.41\times10^{-30}\)](../results/v20vvrest_projection.json)。这个对照检验角约化和全维恢复。
* [九角检查](../tests/v20vvrest_check.py) 按 \(\max|\Delta|/(1+|\mathrm{ref}|)\) 比较。裸 RV 前三极与不经 W 或 \(I'_4\) 的直接 NLO 因子化路线相差 \(1.21\times10^{-11}\) 以内。单极与旧投影及另一次四体网格相差 \(7.57\times10^{-5}\) 以内。Fff 包括常数对[直接裸泡积分](../results/v20hardff_raw.json)的差低于 \(1.38\times10^{-10}\)。
* 与 [v20hardpole](../results/v20hardpole.json) 的四个极点对照及与 \(H_3\) 的复合核验使用了共同输入，属于代数和数据接口检查。W 和四体树的数值截断尚无严格总误差界。

~~~powershell
$env:PYTHONPATH="$PWD\build\lib;$PWD\src"
$env:OPENBLAS_NUM_THREADS=1
python src/v20vvrest_build.py
python tests/v20vvrest_check.py
python tests/v20vvrest_projection.py
python src/v20vvrest_join.py
python src/v20vvrest_mom_run.py 0.25 6 4 14 8
python src/v20vvrest_mom_run.py 0.75 6 4 14 8
python src/v20vvrest_sides.py
~~~

~~~python
from v20vvrest import saved, offset, three, assemble, read, evaluate
raw = evaluate("0.5")  # 7 色 × 5 个 Laurent 系数
p = saved("0.5")
H4 = read("v20vvrest_midpoint")["H4"]
RV = assemble(p, H4)["RV"]
# 新角度可先求三体，再传入对应角度的 W、B4 原始行。
proj = three("0.37", digits=23, balls=True)
# p = offset("0.37", W=W, B4=B4)
~~~

W 按 FFF、FFA、FAA、FFf、FAf、S 给出 \(b^{-2},\ldots,b^2\)。B4 的前四行按 \(G_F,G_A,D_q,E_0\) 给出 \(b^{-2},\ldots,b^1\)。任意新角还需求该角的有限差。
