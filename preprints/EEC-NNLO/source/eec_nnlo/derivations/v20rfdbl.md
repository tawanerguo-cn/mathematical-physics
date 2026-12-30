# 同时带 012 和 013 质量的四体共线簇

本节处理 [四体共线表](v20rfour.md) 中 \(I=(7,11,15^k)\) 的全部外分母，其中 \(k=0,1,2\)。用 \(b=-\epsilon,\ h=1+b\)，输出采用 \(K\) 单位，对开角谱的贡献为 \(z^{N-1+3b}K_N(b)/16\)。这里不合并其它簇，也不重整化。\(N=1\) 时，[输入清单](../results/v20rfdbl_1_groups.json) 共 148528 条，包含 FFf 和单态 S。角度的整数次幂发生变化后，[最低幂的双质量解](v20jetdbl.md) 需要以下扩展。

[首个普通角幂的逐色结果](../results/v20rfdbl_1_total.json) 按下表排列。三重极给出精确值，其余列为近似值。更高极点逐色为零。

|颜色|输入行数|\(b^{-3}\)|\(b^{-2}\)|\(b^{-1}\)|\(b^0\)|
|---|---:|---:|---:|---:|---:|
|FFF|32,772|\(-272/225\)|13.763044|−82.792715|343.178094|
|FFA|44,173|\(27/20\)|−15.598681|89.205500|−289.641991|
|FAA|57,954|\(-2849/2400\)|14.932479|−109.558026|647.590586|
|FFf|268|0|−0.060952|0.721850|−4.431313|
|FAf|13,050|\(-26/225\)|1.030515|−7.556015|48.469797|
|Fff|0|0|0|0|0|
|S|311|0|−0.000879|−0.015860|0.291169|

文件中 powers 给出 b 的幂次，values 为 K 单位的精确式，spectrum 已除以 16，numeric 是 K 的高精度小数，parts 按降阶后的积分类型拆分。[任意角幂证明](v20rfdbl_allN.md) 给出 \(N\ge1\) 的调节、三主积分递推、积分顺序和权上界。这里的逐色求和只对 \(N=1\) 进行。

设 \(x,y,r,s\) 对应腿 0 至 3，\(T=x+y+r+s\)。记 \(p_0=0,p_1=e,p_2=u,p_3=v,\ e^2=1\)，\(d_{ij}=|p_i-p_j|^2\)。三种内质量为
\[
 A=xy+xr\,d_{02}+yr\,d_{12},\qquad
 B=xy+xs\,d_{03}+ys\,d_{13},\qquad
 H=A+B-xy+rs\,d_{23}.
\]
每个输入 \((c,j,X,D,a,d)\) 的能量单项式是 \(x^{X_0}y^{X_1}r^{X_2}s^{X_3}\)，角幂 \(D\) 依 \(02,03,12,13,23\) 排列，系数为 \((a/d)b^j\)。在射影能量变量中保留
\[
 T^{-5-8b+\delta},\qquad
 \delta=-\sum_i X_i-5+2|I|+|J|.
\]
外分母 \(S_7=x+y+r,\ S_{11}=x+y+s\) 允许重复。公共测度取 [四体射线公式 (1)](v20jetray.md)。[拆分程序](../src/v20rfdbl.py) 在约去内质量时同时调整能量幂，逐项检验 \(\delta\) 的取值范围。下述积分均按维数亚纯延拓解释。

## 独立三体分母的任意角张量

在 \(H\) 缺席时，两腿角积分仅通过 \(d_{23}^m\) 耦合。记 \(U=u^2,\ E=(u-e)^2,\ V=v^2,\ F=(v-e)^2\)，并设
\[
 a_u=(1+U-E)/2,\quad a_v=(1+V-F)/2,\quad
 P=U+V-2a_ua_v,\quad W=4(U-a_u^2)(V-a_v^2).
\]
在垂直于 \(e\) 的 \(2h-1\) 维空间平均相对方位角，得到
\[
 \langle d_{23}^m\rangle=
 \sum_{j=0}^{\lfloor m/2\rfloor}
 {m\choose 2j}\frac{(1/2)_j}{(h-1/2)_j}P^{m-2j}W^j .
\]
[独立分母程序](../src/v20rfdbl_ind.py) 对每个 m 只展开一次。设 \(t=x/(x+y),Y=1-t,R=r/(x+y),S=s/(x+y)\)，则 \(A/(x+y)^2=tY+R(tU+YE)\)。沿用 [独立三体解](v20jetind.md) 的记号 \(J_{df}\)。抵消 A 后的单腿仅余至多一个无质量极点，属于无尺度积分，因此
\[
 J_{df}=-\frac{Y}{R}J_{d-1,f}-\frac{Y}{t}J_{d-1,f+1},\qquad d>0.
\]
只剩 \(U^d\) 时，平移至 \(u-Ye\)，把径向平方替换为 \(-\mu=-tY(1+R)/R\)，再作角平均，有
\[
 J_{d0}=J_{00}\sum_{j=0}^{\lfloor d/2\rfloor}
 \frac{d!(-\mu Y^2)^j (Y^2-\mu)^{d-2j}}
 {(d-2j)!\,j!\,(h)_j}.
\]
探测器互换给另一侧。两类负幂仍只需旧解的初值 \(J_{0,-1},J_{-1,0}\)。\(R,S,t\) 上对数微分方程的维数仍是 48 或 64。最后的总能量因子改为 \((1+R+S)^{-5-8b+\delta}\)。[逐项结果](../results/v20rfdbl_1_ind.json) 的 label 为拆分前 H 的重数，0 代表原始 \(I=(7,11)\)，1 和 2 表示消去 H 后的贡献。

## 至多一个角极点的任意整数移动

[程序](../src/v20rfdbl_dbl.py) 沿用 \(A,H\) 的 Feynman 合并与三分量 Cauchy 连接。设 \(p=\omega^2,\ Q=z^2\)，定义
\[
 J_{ij}(Q)=\int d\mu(\omega)
 \frac{p^{i+3b}}{(1+p)^{j+8b}|\omega-z|^2},\qquad
 M_{ij}=\mathrm B(i+4b,j-i+4b).
\]
本节记号 \(J_{ij}\) 与上一节独立。由
\(\partial_\omega\cdot[(\omega-z)p^{i+3b}(1+p)^{-j-8b}/|\omega-z|^2]\) 的积分可得
\[
 (j+8b)(1+Q)J_{i,j+1}
 =(j+3b-i)J_{ij}+(i+3b)QJ_{i-1,j}+b M_{ij}.
\]
这与 \(J_{ij}=J_{i,j+1}+J_{i+1,j+1}\) 配合，足以将正 i 逐次降低。若 \(j<0\)，先按二项式展开整数部分。对 \(i<-1,\ j=0\)，倒置两个向量给
\[
 J_{ij}(Q)=Q^{-1}J_{j-i-1,j}(1/Q).
\]
因此任意整数只需 \(M_{00},J_{00},QJ_{-1,0}\)。每个 Beta 因子先抽出 b 的阶，再做有理 Taylor 展开。[测试](../tests/v20rfdbl_test.py) 在 132 个整数对上核验倒置、分母拆分和 Beta 关系。独立三体的 \(N=0\) 输入给出 776 条角积分结果，逐项与既有程序相同。

## 两个角极点

令 \(E=d_{12}\)，同向取 \(F=d_{13}\)，交叉取 \(F=d_{03}\)。分子中的 \(d_{02},d_{23}\) 分别由 \(A-xy-yrE,\ H-A-B+xy\) 解出，另一腿同理。每次抵消分母后按剩余分母类型分流。抵消 A 或 B 的项采用 [高斯叶节点积分](../src/v20rfdbl_one.py)。这时缺席三体质量的外腿 w 在参数 u 下变换为 \(T+u x_w\)，故对旧有理权额外乘 \((T+u x_w)^\delta\)。对 \(\Gamma(n-2h)\) 的整数指标，下降到 \(n<1\) 时用 Gamma 递推逐步延拓。


## 任意 N 的最高切割

在 \(A=B=E=F=0\) 上有 \(d_{02}=-y/r\)。同向时 \(d_{03}=-y/s\)，交叉时 \(d_{13}=-x/s\)。两种方向都满足 \(rs\,d_{23}=H+xy\)。[全阶检验](../src/v20rfdbl_theorem.py) 直接读取还未乘角展开因子的表，按 [四体共线展开](v20rfour.md) 的原始整数 j 分开处理。对每个单项式，分子若含 \(d_{23}^m\)，保留
\[
 (rs)^{-m}\sum_{\ell=0}^{\min(k-1,m)}
 {m\choose\ell} H^\ell(xy)^{m-\ell}.
\]
这一步在 \(k=2\) 时也考虑了单极点系数。同向对 \(r,s\) 对称化，交叉同时交换 \(x,y\) 和 \(r,s\)。以 \(T^{j-3}\) 补齐次度后，[原始各组有理恒等式](../results/v20rfdbl_1_allN_cut.json) 表明 \(H^{-2}\) 系数和 \(j\le2\) 的全部最高切割均为零。\(j=3\) 的 \(H^{-1}\) 系数只剩 [零阶同向与交叉标量](v20jetdbl.md)。

在最高切割上，\(Q_J=A\) 或 B，故外分母的正阶展开系数不再贡献。两个测量因子 \(B_0,B_1\) 在同向上取 \(-y,x\)，交叉上都取 0。由此**任意 \(N\ge1\) 的最高切割只有同向一项**。在 FFF、FFA、FAA 中依次取
\[
 (1,-3/2,1/2)(1+b)(b^3-3b^2+4b+4)
 \frac{x^2 T}{rs\,ABH E F}
 [t^N]\,(1+t x/T)^{N+1+3b}(1-t y/T)^{N+1+3b}.
\]
对其余颜色最高切割为零。这里最高切割指剔除所有能消去五个分母之一的项后保留的部分。已剔除的项仍要计入总和。

### 同向标量

沿用 [同向标量正参数变换](v20jetdbl.md) 第四节的 \(p=x/y,\ R=r/(x+y),S=s/(x+y)\)。令 \(\ell=N+1+3b\)，则附加权等于
\[
 \frac{\sum_{j=0}^N(-1)^{N-j}{\ell\choose j}{\ell\choose N-j}p^j}
 {(1+p)^N(1+R+S)^N}.
\]
原文的 \(1+R+S=[\lambda+Q+(P-Q)a]/(\lambda-1)\)，\(a=g+(1-G)z\)。因此 g 的原函数仍是一次乘幂，幂次从 \(-3-8b\) 改为 \(-3-8b-N\)，前因子分母也改为 \(3+8b+N\)。落到正射线 \(p,w,R_0,X,Y_0,q\) 上，[初始化程序](../src/v20rfdbl_parallel.py) 只须把上述分子的多项式乘以
\[
 \left[\frac{X(1+Y_0)q(1+R_0)(1+w)}
 {(1+p)\,\mathcal T}\right]^N,\qquad
 \mathcal T=(1+X+q)q(1+Y_0)+[R_0+w(1+R_0)]\big[(1+X)q(1+Y_0)+Y_0\big].
\]
非整数幂和连接矩阵都没有变化。下文直接计算 \(N=1\)。对更高角幂，可以先用 [Gram 递推](v20rfdbl_allN.md) 把同向矩降到三个初值，避免逐阶处理末轴的表观奇点。

对 \(N=1\) 提出 \(2+3b\)，记剩下的标量为 \(\mathcal S_1\)。它等于原同向标量插入 \((x-y)/T\)。[倒数第二轴](../results/v20rfdbl_1_parallel_p2.json.gz) 使用通分和局部展开先消去 X。每次分母约分前，只保留当前求值需要的 b 阶数，以免更高阶的截断残项妨碍因式分解。余下 Y 轴按最后变量 q 先合并每个部分分式的标量多项式，再乘矩阵。[末轴](../results/v20rfdbl_1_parallel_p1.json.gz) 的有理公分母是 \(q^6(q-1)^2(q+1)^2\)。[收缩程序](../src/v20rfdbl_terminal.py) 用到五轴初值和七个对数矩阵，精确得出 [150 个非零字与周期系数](../results/v20rfdbl_1_parallel_words.json.gz)，其中只有 \(0,\pm1\) 三个字母。正轴奇点仍按 \(q+i0\) 取实部。这一极点的物理定义来自对 g 积分的两个端点先相减，未合并前各端点取对称主值。最后的 0 与无穷端每个不可积幂及其对数系数均严格消去。

[归一化标量](../results/v20rfdbl_1_parallel.json) 是
\[
 \begin{aligned}
 \mathcal S_1={}&
 \frac{2\pi^2/9-58/27}{b^2}+
 \frac{2600/81-46\pi^2/27-40\zeta(3)/3}{b}\\
 &-\frac{143149}{486}+\frac{\pi^4}{30}
 +\frac{622}{9}\zeta(3)+\frac{1760}{81}\pi^2+O(b).
 \end{aligned}
\]
[独立留数检查](../tests/v20rfdbl_parallel_check.py) 先在 \(E=F=0\) 取局部双留数，再对单留数保留另一角积分的有限部。能量分数上分开插入 \(x/T,-y/T\)，采用两种次序积分。[两项极点](../results/v20rfdbl_1_parallel_residue.json) 与上式精确相等。

### 有限项的独立实积分

另一次求值保留 \(g\) 原函数的两个端点，先对 \(p,z\) 积分。记 \(u=p/(1+p)\)，则 \(p\) 的附加因子为 \(2u-1\)。设 \(a=3-2b,d=2+4b,c=5+6b\)，原来的 Gauss 平均变成
\[
 \frac{2d}{c}\,{}_2F_1(a,d+1;c+1;w)-{}_2F_1(a,d;c;w).
\]
另一角平均的首参数相应由 \(-3-6b\) 改为 \(-4-6b\)。对 \(1-G\) 的奇点作显式端点减法。[求积入口](../tests/v20rfdbl_quad.py) 和 [四维 Taylor 多项式求积](../src/v20rfdbl_quad.cpp) 直接求出 \(b^2\mathcal S_1\) 的前三个系数，无需末轴矩阵和交错 Euler 和。[12、20、32 点结果](../results/v20rfdbl_1_parallel_numeric.json) 中有限项与精确式的绝对差依次为 \(4.18\times10^{-6},3.19\times10^{-8},7.95\times10^{-11}\) 以下。最后的双留数和单留数误差分别小于 \(1.15\times10^{-12}\) 和 \(6.29\times10^{-12}\)。这些差值用于核对实际求积精度，未给出严格余项界。

## 数值核验和大分子的约分

[原行核对](../tests/v20rfdbl_test.py) 在两组有理数处分别求原始输入与拆分后的有理函数。比较按原 H 重数及颜色分开，14 个非空组合均精确相等。这里保留 \(T^\delta\) 并取 \(T\ne1\)，从而也检查了齐次度。无 H 的 30754 条原始项另作 [能量求积](../tests/v20rfdbl_ind_check.py)，把能量单纯形按四个分数的大小顺序分为 24 区，在每区用相邻分数之比和移位 Legendre 矩求 Mellin 权，再在 \(|b|=0.035\) 的 20 个点投影。该检查沿用角平均，绕过能量上的分部积分、端点匹配及周期表。在 \(b^{-5},\ldots,b^0\) 的全部非空颜色上，[逐项缩放差](../results/v20rfdbl_1_ind_check.json) 的最大值从 10 阶的 \(8.96\times10^{-4}\) 以下降至 15 阶的 \(4.28\times10^{-6}\) 以下，缩放因子是 \(1+|\mathrm{精确式}|\)。

带 H 且至多一条负角边的部分共 95171 条。R、Q、W、S 上 12 条边界射线的非整数指数，可由标量幂的指数加 Cauchy 解的实际分支指数得到。若 \(Q\sim t^v\)，后者为 \(0,4|v|b\)，其中 \(v<0\) 对应倒置式。[逐色扫描](../results/v20rfdbl_1_dbl_fan.json) 的 b 斜率为零的方向都已有正的整数阶。FAf 另在末两轴互换次序后做了精确求值，[原次序](../results/v20rfdbl_1_dbl_FAf.json) 与 [反序](../results/v20rfdbl_1_dbl_FAf_reverse.json) 逐项相同。

对于只保留一个三体分母的 18571 条，分为 42 个非空的分母、角极点与颜色组合。其中有 14 个组的分子逐项与另一色成常数比，可在积分前用有理系数直接验证。未能由普通正射线顺序求解的组，在末轴把正根的两侧连起来。例见 [外分母为 \(S_7\) 的同向组](../results/v20rfdbl_1_one_10.json) 和 [外分母为 \(S_7^2\) 的同向组](../results/v20rfdbl_1_one_11.json)。两例都在 77 维向量的最后一轴验证了 26 个穿越条件。

直接展开所有高阶极点时，部分中间矩阵达到单进程约 1 GiB 的上限。[分块程序](../src/v20rfdbl_chunk.py) 先按有效整数幂分组，一次只作一小组的部分分式，然后把同一指数向量的矩阵在有理数域相加。[稀疏行存储](../src/v20rfdbl_sparse.py) 只在该行参与运算时还原分子与分母。剩余三轴和两轴时，先把齐次规范中的最后一条能量设为 1，使用 [多项式通分](../src/v20rfdbl_projective.py)，再逐个高阶极点求有限阶局部展开。所有传输及颜色合成都用有理系数，未以小数拟合常数。

## 复现

在项目目录设置 Python 搜索路径，包含 build/lib 和 src，且将 OPENBLAS_NUM_THREADS、OMP_NUM_THREADS 设为 1。需要 [四体共线输入生成程序](../src/v20rfour.py) 建立的原始 j 表。若相应 N 表不存在，[输入程序](../src/v20rfdbl.py) 从 j 表只生成这三组。已有各块结果时，最后两条命令即可核对解析求和与保存的独立检查。

~~~text
python src/v20rfdbl.py 1
python src/v20rfdbl_theorem.py
python src/v20rfdbl_top.py 1
python src/v20rfdbl_ind.py 1
python src/v20rfdbl_dbl.py 1 4 --direct
python src/v20rfdbl_dbl.py 1 4 --reverse
python src/v20rfdbl_dbl.py 1 0 1 2
python src/v20rfdbl_pack.py 1
python src/v20rfdbl_fast.py 1 0 2 9 --verify
python src/v20rfdbl_pack.py 1 0 --verify
python src/v20rfdbl_parallel.py x y
python src/v20rfdbl_terminal.py
python tests/v20rfdbl_parallel_check.py
python tests/v20rfdbl_quad.py 12 20 32
python tests/v20rfdbl_test.py rows
python tests/v20rfdbl_ind_check.py 10 15
python tests/v20rfdbl_fan.py
python src/v20rfdbl_sum.py
python tests/v20rfdbl_complete.py
~~~

[单三体收缩](../src/v20rfdbl_pack.py) 逐组保存。用组号限制重算范围，已有结果自动跳过。受内存限制的组在 build 目录分阶段保存中间表，文件名含输入系数与积分顺序的摘要。变更解法后从零重算应使用空的中间目录。若保留 [倒数第二轴结果](../results/v20rfdbl_1_parallel_p2.json.gz)，同向标量可从命令中的 y 单独恢复。末轴的连接矩阵不依赖 N，缺少零阶缓存时按同一个方程重建。直接实积分检查需要本机 C++17 编译器。

