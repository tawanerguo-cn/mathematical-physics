# 裸五体双实辐射的逐角汇总

用 [v16all](../results/v16all.json) 的 630 个原始分母作唯一索引。编号从 0 开始，形状 \(i\) 对应[带权表](../results/v20_RR.jsonl.gz) 第 \(i\) 条记录数组。每个数组合并了无序探测对、颜色、\(b=-\epsilon\) 次数和十条 \(s_{ij}\) 上的分子。采用 Born 归一、CDR、\(\mu=Q\) 与 \(a=\alpha_s/(2\pi)\)，角密度以 \(dz\) 计。表中每组五列按 \(b^{-4},\ldots,b^0\) 排列。电磁矢量流、三色五味的权为
\[
  (64/27,\ 16/3,\ 12,\ 40/9,\ 10,\ 25/3,\ 40/99)
\]
对应 FFF、FFA、FAA、FFf、FAf、Fff、S。Fff 的原始树输入为空。这里没有覆盖 S 的任何原始分母，S 列的零只描述已加的子和。

## 形状划分

[汇总程序](../src/v20rrsum.py)读入[原始分区](../results/v20ledger_partition.json)，验证分母顺序和传给各求解器的计数、掩码、颜色集合、维数幂和数组范围。一个编号只有在该角所有颜色的完整输入都算到常数项时才计入。不同输入档案发生重复时，程序会拒绝重复的主表记录。复算同一编号的重合角只比较一次，原主表保留。以下用组内总表和逐形表两条路径交叉验证中点。

- [原表](v20ledger.md)的 86 形构成一个可加块。其中 44 形的探测器分离，6 形为同分量 2+3，11 形为同分量 1+4，25 形为已解的连通反冲三体。早期重复投影的 597、619、623、628 不再加入。
- 其余 47 个同分量 1+4 分母按来源分成四组。[189](../results/v20master_anti.json)、[68](../results/v20master_68.json)、[193 与 451](../results/v20master_one.json) 共 4 形。[7 或 11](../results/v20rb7_total.json) 对应 20 形，[独立于 7 和 11 的其余分母](../results/v20rb9_total.json) 对应 9 形，[混合三体质量](../results/v20rb14_total.json) 对应 14 形。三份汇总中的 rows 和 pending 合起来必须精确覆盖相应形状。脚本只将通过原始校验的 rows 作为实算输入，并回读每个子表逐项比对。
- [包容矩](../results/v20master_rr.json)覆盖全部 58 个同分量 1+4 形状。\(M_0=\int dz\,R\) 和 \(M_1=\int dz\,zR\) 均在展开前计算。它们不提供固定角值。C 权需 \(6(M_1-M_2)\)，这里另用 Euler 积分直接计算。已按其他方式减除的整色贡献和反项也不参与有限项求和。

## 从半角推广到任意开角

先看一组分子如何投影。沿用[四体共簇推导](v20master_rr.md)的变量 \(h=1+b,\ \eta=2h+1\) 和 \(L=4h-2\)。每种分母给出自己的 Fuchs 系统及其在 \(1/2\) 的初值。外层先用 [stage](../src/v20rb9_fast.py) 将前两次 Euler 变换和所有相邻移位收成一个列向量 \(U\)，外乘行矩阵多项式 \(P(y)=\sum_n P_n y^n\)。其中
\[
 U'(y)=\left(\frac{A}{y}+\frac{B}{y-1}\right)U(y).
\]
保留原有的辅助参数微移后，最后一次投影为
\[
 \begin{split}
 R(z,b)&=\mathcal N\, z^{2h-3}[z(1-z)]^{h-1}
 \sum_n z^n P_n J_n(z),\\
 J_n(z)&=\int_0^1 t^{a+n-1}(1-t)^{d-1}U(zt)\,dt,\\
 \mathcal N&=\frac{e^{-3\gamma_E b}\mathrm B(h,h)\Gamma(2h+1)}
 {2h\Gamma(h)\Gamma(4h-1)},\qquad a=L+\delta,\quad d=4h-1.
 \end{split}
\]
最后的 \(R\) 是一列数，每一行保留原分母和颜色。目的在于消除为每一个 n 单独作解析延拓的代价。将
\[
 \partial_t\big[t^{a+n}(1-t)^d(1-zt)U(zt)\big]
\]
积分，在收敛带中边界为零，随后作亚纯延拓。设 \(M_n=A+(a+n)I\)，则
\[
 M_nJ_n=(M_n+dI)J_{n+1}
 +z(M_n+B+I)J_{n+1}
 -z(M_n+B+(d+1)I)J_{n+2}.
\]
逐次消去低阶 n，行矩阵乘在 \(M_n^{-1}\) 左侧。令 m 为最后保留的阶，用一个 \(2\dim U\) 维系统 \(F=(J_m,W_m)\) 代表余下两项。\(W_m\) 比 \(J_m\) 多乘 \(zt/(zt-1)\)，故
\[
 (M_m+B+dI)J_{m+1}
 =M_mJ_m+(1-1/z)B W_m.
\]
该恒等式可由 \(\partial_t[t^{a+m}(1-t)^dU(zt)]\) 积分推出。得到的结果是 \(\sum_k z^k Y_k F(z)\)，所有外层行都共享该系统。半点初值由高阶 Beta 矩向下递推获得，沿区间作 Taylor 传输。每步长度不大于到最近奇点距离的一半，不借用区间插值。

C 权对每个 \(Y_k\) 作用的左、右两半 Beta 泛函参数为
\[
 (\alpha,\beta)=(3h-2+k,\ h+1).
\]
[实现](../src/v20rrsum_eval.py)提取最小的 k，再把右半区的多项式改写成 \(1-z\) 的幂。为避免辅助方程的共振，在两参数同时加随截断减小的微移。矩阵递推和该微移的数值精度用两圈、原半角和可得的独立 C 权交叉检验。对平方质量 7 的六个形状，先按 \(q^u=x^u\alpha^{-u}\) 合并相同连续移位的 \(1-x\) 多项式，再消去三阶导数，免去每个分子单独展开整条连续递移链。

## 独立核对最高极

[程序](../src/v20rrsum_poles.py)先按原始掩码切分 [v17beta](../results/v17beta.json.gz) 和 [v17qbeta](../results/v17qbeta.json.gz)，对 47 个待扩充的同分量 1+4 形状逐个积分，再对 497 个剩余连通形状合并积分。86 形使用[此前已单算的商空间结果](../results/v20ledger_exact.json)。这样可以直接检验逐形的 FFF、FFA、FAA 四极和 FFf、FAf 三极。对每个实际的覆盖集合，已解与未解相加后符号化简，均严格复现对应的全 RR 极点。

令 \(M=\log(1-z)\) 并记
\[
 X=\frac{M(z-3)(z-1)}{8z^5}-\frac{5z-6}{16z^4},\quad
 Y=\frac{M(z^2-6z+6)}{4z^5}-\frac{3(z-2)}{4z^4},\quad
 Z=\frac{M(3z^2-14z+12)}{4z^5}-\frac{2z-3}{z^4}.
\]
新增的 47 形中，只有九个形状在上述五个系数上非零。下表列出全部非零项，始终按 b 展开。

|编号|FAA 四极|FAf 三极|
|---|---:|---:|
|30|0|\(4X/9\)|
|170|0|\(-4X/9\)|
|193|0|\(Z\)|
|234|0|\(4X/9\)|
|257|0|\(Y\)|
|439|\(4X\)|\(Y\)|
|448|\(X\)|0|
|504|\(X\)|0|
|590|0|\(4X/3\)|

这九形都已算到中点常数。加入 [243](../results/v20rb14_243.json) 和 [335](../results/v20rb14_335.json) 后，同分量 1+4 的全部 58 形在中点都已算到常数。中点小计包含 44 个探测器分离的形状、6 个同分量 2+3 形状、58 个同分量 1+4 形状和 25 个连通反冲形状，合计 133 形、162762 条记录。余下 497 个编号全是连通形状。对中点所用的固定编号集合，独立求出的全角四极 FAA 以及三极 FAf 为
\[
 \begin{split}
 R_{\mathrm{FAA},-4}(z)&=
 \frac{M(74z^3-557z^2+1078z-586)}{64z^5(z-1)}
 -\frac{640z^2-2355z+1758}{192z^4(z-1)},\\
 R_{\mathrm{FAf},-3}(z)&=
 \frac{M(68z^3-472z^2+791z-372)}{36z^5(z-1)}
 -\frac{401z^2-1210z+744}{72z^4(z-1)} .
 \end{split}
\]
同集合的 FFf 三极与 86 形结果一致。上面两式的 C 权分别为 \(-1919/192+37\pi^2/32\) 和 \(-1273/72+17\pi^2/9\)。

[极点余量表](../results/v20rrsum_poles.json)另列
\[
 D_j(z)=-[\mathrm{VV}+\mathrm{UV}+\mathrm{RV}]_j(z)
               -[\mathrm{RR}_{\rm covered}]_j(z),\qquad -4\le j<0.
\]
三切数据来自[全极点表](v20hardpole.md)，与全 RR 因子化共享部分反项。除刚才独立验证的五项外，这些数值是未解部分所需满足的约束，不能用于宣称已经逐形积分。C 权用 [v20ledger_constraints](../results/v20ledger_constraints.json) 的全 RR 约束，只到 \(b^{-2}\)，其中前三色的双极有数值图册误差。所有余量表均不反推常数项。

## 逐形先积分与先展开的差别

编号 30、170 提供了一个非零检验。它们的 FAf 三极在开角分别是 \(4X/9\) 和 \(-4X/9\)。以下取 30 的符号。给所有项同时乘 \(z^\rho\)，用
\[
 \int_0^1 z^{t-1}\log(1-z)\,dz
 =-\frac{\psi(1+t)+\gamma_E}{t}
\]
计算，再让 \(\rho\to0\)，得到开角系数的普通积分
\[
 M_1^{\rm open}=\frac1{108},\quad
 M_2^{\rm open}=\frac7{72}-\frac{\pi^2}{108},\quad
 C^{\rm open}=\frac{2\pi^2-19}{36}.
\]
在未展开的五体相空间上先积分，独立[包容结果](../results/v20master_rr.json)给出的 \(M_1\) 三极数值符合 \(1/72\)。为查明 C 权的差异，[交换积分次序](../src/v20rrsum_moments.py)重算了 \(M_2\)。在收敛带内去掉辅助移位，取 \(a=4h-2,\ d=4h-1,\ \alpha=3h-2,\ \beta=h\)，于是 \(a=\alpha+\beta\)。在末层 Euler 核令 \(x=zt,\ y=(z-x)/(z(1-x))\)，得到
\[
 \begin{split}
 M_1/\mathcal N &=\mathrm B(d,\beta)
 \int_0^1 x^{\alpha-1}(1-x)^{d+\beta-1}P(x)U(x)\,dx,\\
 M_2/\mathcal N &=\mathrm B(d,\beta)
 \int_0^1 x^\alpha(1-x)^{d+\beta-1}P(x)U(x)
 {}_2F_1(1,d;d+\beta;1-x)\,dx .
 \end{split}
\]
第二式中多出的因子源于 \(z=x/[1-(1-x)y]\)。乘入 Gauss 函数后，用它的一阶非齐次方程把乘积 \(U\,{}_2F_1\) 和 U 放在同一系统里，直接作一次 Beta 投影。这样避开了前面固定角法最后的相邻移位及其 C 权传输。

[复算表](../results/v20rrsum_moments.json)显示，30 的 \(M_2\) 三极与上述普通积分相符。用独立包容 \(M_1\) 和这一路的 \(M_2\) 计算 \(6(M_1-M_2)\)，与直接维数积分得到的 C 权从 \(b^{-4}\) 到常数逐阶吻合，最大缩放差小于 \(3.17\times10^{-24}\)。30、170 的 C 权三极与各自开角三极积分之差分别在所示精度内等于 \(+1/36,-1/36\)，二者在本表相消。这一结果来自两条路径的数值比对，未证明全部维数矩可逐形交换积分和展开。因此逐形最高极验证限定在开角，C 权的相应差另列在极点表 C_dimensional_minus_open_nonzero 下。


## 实算边界、数表与复现

[逐色五阶表](../results/v20rrsum.json)的 values 逐角采用该角已通过验证的所有形状，common_values 固定为九角和 C 权编号的交集。可同时查阅 [CSV](../results/v20rrsum.csv)、[数表与检查结果](v20rrsum_table.md)和[覆盖表](../results/v20rrsum_coverage.json)。查缺失编号时，先由 sources 中该角的 coverage 读出块名，再查覆盖表 blocks 对应块的 uncovered.ids 和 uncovered.ids_by_color。quartet_M0_M1_without_finite 给出已有包容双矩但缺该角完整常数的同分量 1+4 编号。早期记录的重复编号不会因来自不同文件而成为新贡献。极点表 all_raw_ids 保留 630 个原始编号的上述五个极点，每形五数中某一项为零不改变该角的有限项覆盖情况。

[程序检验](../tests/v20rrsum_check.py)另外用各归档的整组总数核对中点，验证重复编号、缺色和缺常数三种输入都会被拒绝。对 189 采用另一条[通用连续递移和 Euler 路径](../results/v20rrsum_offgrid.json)，与原先对小系统分别积分的步骤比较，覆盖 0.01、0.5、0.99 和 C 权，最大缩放差小于 \(8.3\times10^{-22}\)。另在 0.37 将 189 直接计算的值与[原 86 形独立重算](../results/v20ledger_recheck.json)相加，三色五味的五个系数为
\[
 (5.47882886,\ -50.8123854,\ 199.8541404,\ -287.8297192,\ -1252.13762).
\]
该点仅用于验证 87 形的求值路径。平方质量 7 的六形最初使用[短截断](../results/v20rrsum_first7.json)，在两个最靠端点的角度未通过双圆检验。把截断阶从 120、152 提高到 208、244，同时预先合并多项式后，[新两圈](../results/v20rrsum_eval_rb7.json)在全部投影上最大缩放差小于 \(7.85\times10^{-16}\)。这里的稳定性仅为不同参数下的实测差，同一分子和共享递推中的系统误差仍可能保留。

30、170、341 的[初次逐角传输](../results/v20rrsum_first_cross.json)也在 0.01 处出现截断阶不足，其余八角和 C 权通过。保留成功值及原高阶结果作对照，只追加一圈 \((n_b,r_b,N)=(12,0.004,220)\) 计算 0.01 并复核中点，[新圈与原高阶对照](../results/v20rrsum_eval_rb7_cross.json)的最大缩放差小于 \(5.47\times10^{-19}\)。

在项目根目录将 build/lib 与 src 加入 PYTHONPATH，设 OPENBLAS_NUM_THREADS 为 1。若已归档的输入或其他组的 total 更新，以下首行会按新编号重算汇总、高极核对、测试和数表，不重复昂贵的逐形角积分。第二行重算 189 的校验点，后两行示范按指定编号集合取值。

~~~powershell
python src/v20rrsum_report.py --refresh
python tests/v20rrsum_check.py --off-grid
python src/v20rrsum_at.py 0.01 0.50 0.99 C_parameter --subset common
python src/v20rrsum_at.py 0.37 --ids 189
~~~

[全角入口](../src/v20rrsum_at.py)保留 86 形作基础。common 固定十个投影共有的形状，midpoint 固定中点已算的全部形状，base 仅取 86 形，另可传入 ids 指定新增形状。对已归档的角优先读取已验数据。未归档的角直接从相应积分系统求值，逐形和中点原表比对，双圈缩放差未通过 \(10^{-10}\) 的目标时会报告具体角度和截断参数。可通过 extra 增大截断。单点可用 v20rrsum.evaluate('0.5',subset='midpoint') 返回七色和三色五味五列系数。C 权的基础 86 形采用原有维数矩归档，不走开角插值。

如需按小批重算新增形状的九角和 C 权，命令如下。每组分别写出 v20rrsum_eval_ 开头的子表。每个形状按原始 b 幂从 \(b^{-6}\) 记录至常数，以便检查多余极点。最后统一汇入。

~~~powershell
python src/v20rrsum_eval.py master_68 master_one rb9_mass rb9_one --save
python src/v20rrsum_eval.py rb7 rb9_439 rb7_cross --save
python src/v20rrsum_retry.py
python src/v20rrsum_moments.py
python src/v20rrsum_report.py --refresh
~~~

[分组接口](../src/v20rrsum_eval.py)沿用各源模块的精确分子和内部系统，私有函数命名空间只替换末层 Euler 投影。对于仅有中点实算的形状也列出了所需的分组接口。导入接口的测试只检查入口存在，不能当作这些形状的九角和 C 权已经验证。具体哪些角已经跑完，始终以逐角覆盖表为准。

尤其要区分中点计算与端点附近的数值稳定性。对大次数的 Euler 矩，从中点向 0 反向传输可能放大本应消失的齐次解。335 在小角试算中出现过这类放大。中点使用原有权函数直接求矩，另有包容 \(M_1\) 核对。对 335 的 FFF，增大末层及内部截断阶数后，[两种递推方向](../results/v20rb14_grid_335_0.json)在 \(b=0.043\) 的九角和 C 权上最大缩放差为 \(5.56\times10^{-16}\)，出现在 \(z=0.99\)。这只检验了单个维数和一种颜色，未计入逐色 Laurent 表的全角覆盖。

