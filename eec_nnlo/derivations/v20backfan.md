# 背对背展开的极点与尺度

取 \(y=1-z,\ r=z/y,\ b=-\epsilon,\ h=1+b\)。沿用[全色输入](v20analytic.md)的开区间谱 \(E\)，四体树 U 先不乘耦合矩阵和 \(1/b\)。本文均讨论 \(y>0\)，不含两粒子末态的 \(\delta(y)\)。

## 1　大 x 角卷积

[原 Mellin 核](v20mellin.md)的每根射线有整数下界 \(L\)，角变量次数 \(w\)，固定 \(\alpha\) 的斜率 \(S\)。移动分母取 \(p\ge L\)，写成
\[
 p+(S+w)b-w\lambda,\qquad \lambda=2+b-\alpha .
\]
负向 \(w=-d\) 时置 \(n=p/d,\ m=S/d\)，就有根 \(\sigma=-n+(1-m)b\)。式中 \(S\) 必须用 [info](../src/v20mfan.py) 的输出，不能再减一次 w。在 \(r>1\)，反演时 \(1/(\sigma-\lambda)\) 的核满足
\[
 -r^\sigma B_{1-1/r}(J,\sigma)
 =-r^\sigma B(\sigma,J)
 +\sum_{q\ge0}\frac{(-1)^q\binom{J-1}{q}}{\sigma+q}r^{-q},
 \qquad J=3+jb .
\]
右侧第一项乘入公共因子得到
\[
 [zy]^b z^{-3-2b}r^\sigma
    =z^{-3}(y/z)^{n+mb}.
\]
第二项以及正向锥在 \(x<1\) 的整段只给 \(m=1,n\ge0\)。高阶根只需在 \(\sigma\) 求导，因此在一般 b 下重数 \(d_\sigma\) 至多产生 \(\log^{d_\sigma-1}(y/z)\)。对 RR、RV 有 \(j=4\)，对 U 有 \(j=3\)。当 \(m=j+1,\ n\ge3\)，\(1/\Gamma(\sigma+J)\) 在该根恰好有一阶零。先降一重再取普通角 Taylor 级数。较低 n 的项因 \(z^{-3-n-mb}\) 与 \(\log z\) 仍能传到较高阶。

[射线核对](../src/v20backfan.py)逐条检查负向 \(w=-2\) 只出现在 RV，所有非圈坐标均偶，所有圈坐标均奇。圈 Schwinger 参数在 D 和 K 中总是成对出现，H 是其一次和。将各分母的最低幂提出后，Taylor 各项在此轴上都加偶数。N 根圈线、第 \(r_\Delta\) 层 Laplacian 留下的圈变量分子次数为 \(u\) 时，整数起始幂的模二部分为
\(N+|u|-(4-N+2r_\Delta+|u|)=0\bmod2\)。
因此完整的同族极点没有半整数幂。此判定作用于原多项式的 Taylor 项，不能把一次 \(1-t\) 拆项当作原多项式系数。

## 2　同斜率极点的次数

对每个 \(m,n\)，置 \(T=\{i:w_i<0,\ S_i=-mw_i,\ L_i\le -nw_i\}\)。按非 T 的顶点在前作拉取剖分。同一单纯锥中 T 顶点的最大个数，等于**全部极射线都在 T 中的共同法扇面**的最大维数。沿拉取递归，在第一次取到 T 顶点前，若未达到单纯面，则该步的整个面都在 T 中。在单纯面上则 T 子集本身就是面。反向不等式来自对每个全 T 面的剖分。不同 \(m,n\) 可以用不同的顺序，因为留数与剖分无关。

[逐面实现](../src/v20backfan_faces.py)把每根射线在每个分母上达到最低次的单项式记成位集。候选面所含射线的对应位集，须在每个分母上有非空交。把同时含有这些交集的全部射线加入，就是最小共同面。递归增加一根射线并取最小共同面，凡加入非 T 顶点即剪枝，严格递增链的最大长度就是维数。另一路直接在 [Pull](../src/v20sector.py) 的满维锥上按非 T 在前的顺序递归。两种方法都只用整数。

用 \(T_0=\{i:w_i\le0,\ L_i\le -nw_i\}\) 不分斜率可约束有限项的对数次数。把 \(\lambda=-n+bt\) 代入原核，每条 T 轴至多给 \(1/b\)，反演 \(d\lambda\) 贡献 b。若 \(n\ge0\) 且 \(n<3\)，Beta 另给一阶极点。\(n\ge3\) 时 Beta 的分母 Gamma 同阶发散，整体不再多给一阶。在小圆上避开全部固定的 t 极点后，取 \([b^j]\) 所能产生的对数次数因此至多
\[
 \dim_{\max}(T_0)-1+\mathbf1_{0\le n<3}+j.
\]
单纯正向锥的 Taylor 支需另行计入。它的轴满足 \(w\ge0\) 且 \(L_i+n w_i\le0\) 时才可能给 \(1/b\)，因此 \(n=0\) 即给一致上界。极点计数允许不同分子的最低次数分别取到，通常偏宽，不能据此断言最上层系数非零。

## 3　另一张法扇

[高斯推导](v15gauss.md)第一步固定各旁观腿的 \(v_i\)，用 \(\xi=(1-z)/z\) 作角变量。记 \(k=3\) 对 RR 和 RV，\(k=2\) 对 U，\(N_s\) 为旁观腿条数。取 \(\xi^\nu z^3 E\,d\xi\) 的矩，它等于原角矩 \(\alpha=1-\nu\)。令
\[
 g_{ij}=1+\sigma_{ij}+\sum_{I\supseteq\{i,j\}}t_I+
  \sum_{\{i,j\}\subseteq M_\ell\triangle M_r,\ \ell<r}t_\ell t_r ,
\]
最后一项只用于 RV。固定探测腿为 0、1，定义
\[
 C=g_{01}+\sum_i v_i g_{1i},\qquad
 M_{ij}=\delta_{ij}(g_{0i}+\sum_\ell v_\ell g_{i\ell})-g_{ij}v_j,\qquad
 Q=\det M,\qquad P=v^T\operatorname{adj}(M)\mathbf1 ,
\]
取 \(g_{ii}=0\)。高斯积分的角半径为 \(W=P/Q\)。对每一项先把全部源微分保留，未写出与尺度无关的常数时，矩核为
\[
 \frac{\Gamma(h+\nu)}{\Gamma(3+(k+1)b+h+\nu)}
 \int \prod_i(v_i^h\,d\log v_i)
       \prod_I(t_I^{d_I}\,d\log t_I)
       Q^{-h} C^{-3-2b} (P/Q)^\nu
       \prod_\ell(t_\ell^{1+u_\ell}\,d\log t_\ell)
       H^{-4+N-2r_\Delta-|u|-2b}.
\]
圈外去掉最后两个因子。圈内 \(H=\sum t_\ell\)。树图归一与 \(p+\nu\) 参见高斯推导，圈按[实虚张量](v18rv.md)的同次平移。\(w'=\deg P-\deg Q>0\) 才给 \(\xi\to0\) 的移动极点。其
\[
 S'=\sum_i\deg v_i-\deg Q-2\deg C-2\deg H,\quad
 m=S'/w',\qquad \nu=-1-n-mb .
\]
整数幂的下界按每个源微分的赋值递推。[另一张法扇程序](../src/v20backfan_raw.py)直接从 \(P,Q,C[,H]\) 重建本原射线。一般 b 下原表示和此表示来自同一个积分，非零格点及其重数必须同时满足两张表。

## 4　负向展开有非零收敛盘

令 \(q_i=-w_i\) 对负向锥。对同族每个分母先提出锥上的最低次，记其正系数余多项式为 \(\widetilde P\)，取
\(\kappa=\max\widetilde P(\mathbf1)/\widetilde P(0)\)。
[原锥表](../src/v20cones.py)的每族末列正是这一上界。取
\[
 0<\epsilon_0<\epsilon_1<\min(1,1/(\kappa-1)).
\]
任取非空主动轴子集 \(A\subseteq\{i:q_i>0\}\)。在这些坐标的复盘 \(|t_i|\le\epsilon_1\) 内，其余坐标实且在单位立方体上，把余多项式拆成不含 A 的项及其余项。前者至少为 \(\widetilde P(0)\)，后者模至多
\(\epsilon_1(\widetilde P(\mathbf1)-\widetilde P(0))\)。
所以实部一致正。被动轴还可以取一个小的复邻域。对被动轴按[分部积分](v20rconv.md)式 (5) 正则化只用固定次数的导数，不损伤 A 的几何衰减。

把所有主动轴在 \(\epsilon_0\) 切开，A 取当前块小于 \(\epsilon_0\) 的主动轴。按 Cauchy 展开这些轴，移到 \(\Re\lambda=-H,\ H=N+1/4\)。小轴每项的积分分母含 \(L_i+k+q_i\lambda+(S_i+w_i)b\)。因 \(q_i=1,2\)，取足够小的 b 圆后模至少为 \(1/8\)。各级的绝对和由 \((\epsilon_0/\epsilon_1)^k\) 控制。大轴的积分直接取绝对值就足够。整个 Mellin 核在此线上有上界
\(C\,\epsilon_0^{-H\sum_i q_i}\)，C 与 H 和虚部无关。正向锥的主动轴在左侧远线有界，因为 \(x<1\)。

反射公式给出
\[
 B(\lambda,J)=\Gamma(J)
 \frac{\sin\pi(\lambda+J)}{\sin\pi\lambda}
 \frac{\Gamma(1-\lambda-J)}{\Gamma(1-\lambda)} .
\]
在这些左移线上正弦比一致有界，Gamma 比为 \(O((1+|\lambda|)^{-\Re J})\)。实 \(\xi=1/r\) 的余项故随 \((\xi\,\epsilon_0^{-\sum q_i})^H\) 几何衰减。若某些整数指数需先移位才有共同基本带，可先加独立正规化幂使两侧分离，逐一跟踪极点回到原处方。越过原线的有限多个低阶格点不影响远线界。复邻域对每个整数格取边长 \(1/2\) 的正方形，中心在 \(\lambda=-N\)。同法估计边界即可得到同一几何因子，\(\arg\xi\) 固定有界时额外因子一致有界。每格内各斜率先在一般 b 下合并，随后取 Laurent 系数。由此取
\[
 D=\max_{\rm family}\left(\max(1,\kappa-1)^{\,W}\right),
 \qquad W\ge\max_{\rm cones}\sum_i q_i,
 \qquad
 0<|y|<1/(1+D)
\]
即可保证各幂对数列的局部收敛。这里只给可证的下界，未断言最近奇点在该圆上。[计算程序](../src/v20backfan_radius.py)的 W 取同族负射线绝对角次数最大的 d 个之和，d 为锥维数。

## 5　直接积分的两个检验

令 \(u_i=v_i|y_i|^2,\ p_i=\sqrt{u_i v_i}\,e_i\)，\(e_i\) 是 \(2h\) 维单位向量。以角平均归一为 1 的约定，裸树的公共系数为
\[
 \frac{e^{-k\gamma_E b}}{2h\,\Gamma(h)^k}.
\]
测度为 \(\prod_i(u_i v_i)^h d\log u_i\,d\log v_i\)。每个迹项使用未归一边
\(\hat s_{01}=1,\hat s_{0i}=u_i,\hat s_{1i}=v_i,\hat s_{ij}=v_i u_j+u_i v_j-2p_i\cdot p_j\)，另乘
\(\Sigma^{-(k+2)h-2+k-\nu}|\sum_i p_i|^{2\nu}\)。
常用角平均与径向积分为
\[
 \begin{aligned}
 &\int_0^\infty D^t
 \langle|\sqrt A\,e+\sqrt{P D}\,n|^{2\nu}\rangle_n\,d\log D
  =(A/P)^t A^\nu\,{\cal R}(t,\nu),\\
 &{\cal R}(t,\nu)=
 \frac{\Gamma(h)\Gamma(t)\Gamma(h+\nu)\Gamma(-t-\nu)}
      {\Gamma(h-t)\Gamma(-\nu)\Gamma(h+t+\nu)}.
 \end{aligned}
\]
它由二点欧氏卷积得到，先取 \(0<\Re t,\ \Re(h+\nu)>0,\ \Re(t+\nu)<0\)，再亚纯延拓。若单项的其它径向积分没有共同收敛区，可先移位传播子和源的幂。

### 5.1　U 的 \(m=4\) 首项

固定 \((u_2,v_2)=(q,a),\ (u_3,v_3)=(1/\tau,\tau D)\)。此时
\(\Sigma\sim(1+a)/\tau\)，取 \(\nu=-1-4b\)。交换两条探测腿及两条旁观腿，共检查四种指派。保留迹比的 \(\tau^{-3}\) 系数，单项写成
\[
 a^\alpha q^\beta D^{-d}(1+a)^{-r}(1+a+q)^{-s}.
\]
若 \(d\le0\)，D 卷积的 Gamma 分母使该项为零。若 \(s\le0\)，q 积分无尺度。其余逐项为
\[
 {\cal R}(h-d,\nu)\,B(t,s-t)\,B(x,3+r+s-t-x),
 \qquad
 t=\beta+1-d-2b,\quad x=\alpha+1-d-2b .
\]
最后乘上公共系数。所有项只需共享
\(\exp(-2\gamma_E b)\Gamma(1-3b)\Gamma(1+3b)\Gamma(1-2b)\)，余下是有理函数。[程序](../src/v20backfan_uv.py)按组保留逐色值。

### 5.2　RR 的 \(m=4\) 候选

固定
\[
 (u_2,v_2)=(\tau,a),\qquad
 (u_3,v_3)=(p,\tau D),\qquad (u_4,v_4)=(\tau U,\tau V).
\]
此处 V 是单腿的尺度变量。交换三条旁观腿共六种指派。记
\(B=1+a,\ C=1+p,\ J_0=1+BU,\ K_0=D+CV,\ R=|\sqrt a\,e_2+\sqrt{pD}\,e_3|^2\)。
只有同时含 \(s_{024}\) 与 \(s_{134}\) 的分母才有两个非单项的 U、V 尺度。否则缺少相应尺度的积分为零。这两条边分别给出 \(\tau J_0,\ \tau K_0\)。以 \(\Delta\) 记迹比的最低 \(\tau\) 幂，\(n=3+\Delta\)。在 \(\nu=-1-n-4b\) 取留数，下一阶还需展开到相对 \(\tau\)。

[计算程序](../src/v20backfan_four.py)对 \(\sqrt\tau\) 展开，平均 \(e_4\) 的奇次项为零，二次用
\(\langle(e_i\cdot e_4)(e_j\cdot e_4)\rangle=(e_i\cdot e_j)/(2h)\)。
例如总横动量因子的相对修正为 \(\nu(h+\nu-1)UV/(hR)\)。两条小边 \(s_{24},s_{34}\) 的半次修正同这个角因子之间的交叉项需一并保留。

取平均后把单项记为
\(a^\alpha p^\beta D^d U^u V^v B^i C^j J_0^{-g}K_0^{-\ell} R^r\)。
此处尚未包含共同测度、\((BC)^{-3+n-b}\) 和 \(R^\nu\)。记
\[
 t=2h+d+v-\ell,\quad w=\nu+r,\quad
 A=h+\alpha+t+w,\quad T=h+\beta-t,\quad
 X=3-n+b+h+u-i,\quad Y=3-n+b+h+v-j.
\]
四个径向积分以及角卷积给
\[
 B(h+u,g-h-u)\,B(h+v,\ell-h-v)\,
 {\cal R}(t,w)\, B(A,X-A)\,B(T,Y-T).
\]
各项通用的 Gamma 因子为
\(e^{-3\gamma_E b}\Gamma(1-b)^2\Gamma(1+3b)^2
 \Gamma(1-3b)/\Gamma(1+4b)\)。
所列积分首先给出 \(\xi^n\) 的系数。转换到 y 的常数项时应加上 \((2+4b)\) 倍的 \(\xi^{-1}\) 系数。

## 6　两种坐标的共同结论

在 [RR](../results/v20backfan_RR.json)、[RV](../results/v20backfan_RV.json)、[U](../results/v20backfan_UV.json) 三表里，orders 每行是 \((m,n,d,\text{见证族})\)，其中 \(m=0\) 是第 2 节的 \(T_0\) 上界。每行的重数先保留未乘 Beta 的值。RR 共有 2,349 条负射线，U 有 92 条，RV 有 2,676 条负一次及 1,479 条负二次射线。所有表都已各用一次拉取和一次最小面递归完整复算。

原始高斯坐标的[另一个 RR 表](../results/v20backfan_faces_RR.json)没有 \(m=8,10\)。[RV 表](../results/v20backfan_faces_RV.json)与 [U 表](../results/v20backfan_faces_UV.json)用于额外检验。两表求交，并扣掉完全 Beta 的固定零点，可在**全部整数幂次**使用下列一般 b 的重数上界。1 表示单极点，空格表示该幂族不存在。\(m=1\) 从 \(n=0\) 开始，RR 的 \(m=9\) 从 \(n=2\) 开始，三体项未列入。

|切口|\(m=1\)|2|3|4|5|6|7|9|
|---|---:|---:|---:|---:|---:|---:|---:|---:|
|RR|1||4|1|2|1|1|1|
|裸 RV|1|3|3|1|1|1|1||
|U|1|3||1|||||

这里给的是候选数与上界。额外相消可以进一步降低。原始高斯积分还给出较简洁的有限项上界。把 \(T_0\) 改为所有满足 \(a'_i\le n w'_i\) 的轴，其中 \(a'\) 已扣除 \(w'\)。分母 Gamma 的抵消条件仍为 \(n\ge3\)。对 \(0\le n\le2\)，三个切口的最大共面维数依次为 7、7、4。对 \(n\ge3\) 可令所有 \(w'>0\) 的轴都入选，\(w'=0\) 仍用 \(a'_i\le0\)，\(w'<0\) 在此范围无候选。三者上界分别为 7、8、5。低于零的 n 用第 2 节的负向表即可。于是逐图的保守上界为 RR、RV 的 \(b^0\) 项至多 \(\log^7 y\)，U 的 \(b^1\) 项至多 \(\log^5 y\)。这是未利用迹分子相消的数，不能把七次对数当成物理非零系数。

[收敛盘表](../results/v20backfan_radius.json)给出第 4 节的直接下界，U 为 \(4.36\,10^{-9}\)，RR 为 \(5.12\,10^{-32}\)，RV 为 \(6.55\,10^{-43}\)。更精确的分数见表。这些值用于保证级数存在，未用于远离端点的数值计算。

### 6.1　如何把原始射线变成物理尺度

对 \(Q=\det M\) 在边权 \(g_{ij}\) 求导，\(\partial_{g_{ij}}\log Q\) 给高斯中该二次型的期望，差一个公共径向尺度。故每条射线上可取
\[
 \operatorname{ord}\hat s_{ij}
 =\operatorname{ord} C+\operatorname{ord}(\partial_{g_{ij}} Q)
             -\operatorname{ord} Q
\]
用于二次型。常数边取零，\(1i\) 取 \(v_i\) 的次数。[实际重建](../src/v20backfan_patterns.py)覆盖[全部 RR 候选](../results/v20backfan_patterns_RR.json)和[全部 RV 候选](../results/v20backfan_patterns_RV.json)的 \(n\le0\)。这里只对树图以下几组继续作逐面积分。

为验证取整面时没有遗漏一个零模，记 \(\alpha_i,\beta_i\) 为 \(u_i,v_i\) 的次数，\(\sigma\) 是全部边次数的最小值。将 Schwinger 总尺度取成 \(\tau^{-\sigma}\)，外参数 \(t_I\) 取成 \(\tau^{\sigma-\operatorname{ord}\hat s_I}\) 乘自由变量，横动量 \(p_i\) 除以 \(\tau^{(\alpha_i+\beta_i)/2}\)。这使所有二次型系数不发散。唯一的额外变化是下面 \(m=6\) 的两条近平行腿，要把相对横动量再除以 \(\sqrt\tau\)。令此情形 \(\ell=1\)，其余取 0。缩放后二次型行列式的次数为
\[
 \operatorname{ord}Q-N_s\sigma+\sum_i\alpha_i+\ell .
\]
[整数测试](../tests/v20backfan_physical.py)逐面核对它恰为零，且 \(\operatorname{ord}P-\operatorname{ord}Q=1,\operatorname{ord}C=\sigma\)。由于矩阵为正半定极限且行列式非零，归一化后的横动量高斯积分没有额外退化方向。先对正参数内部按所需阶作 Taylor，再把积分按亚纯处方延拓，就能从此物理坐标直接计算同一 Mellin 留数。总径向和每个外参数都可积回未归一的 \(\Sigma,\hat s_I\)。在保留测量幂时，可以先对足够大实部的 \(\nu\) 做有限阶角展开。零动量附近的高斯矩按解析延拓给相同结果。

[逐面证书](../results/v20backfan_physical.json)覆盖 U 的 11 条，RR 的 \(45+370+45+178\) 条。U 的 \(m=4,n=0\) [全三色结果](../results/v20backfan_uvfour.json)都是零，但 13 个族色组合分别不为零。RR 的 \(m=4\) [逐条配对](../results/v20backfan_match_RR.json)没有多余项或缺口。第 5.2 节的展开还用[笛卡尔坐标](../tests/v20backfan_check.py)在横向维数 2 和 3 直接按原不变量重建，分别检验 4,401 个不同幂与角阶的组合，[全部有理相等](../results/v20backfan_cartesian.json)。

定义
\[
 {\cal F}_4(b)=e^{-3\gamma_E b}\,
 \frac{\Gamma(1-b)^2\Gamma(1+3b)^2\Gamma(1-3b)}{\Gamma(1+4b)} .
\]
[精确结果](../results/v20backfan_four.json)在 \(n=-1\) 所有颜色为零。在 \(n=0\)，以 \(b^4/{\cal F}_4\) 乘上 \(m=4\) 支的系数，在前面三个颜色依次得到
\[
 \begin{aligned}
 F^3 &:~\frac{-1-5b-b^2+18b^3+b^4-21b^5+9b^6}{3(1+b)^4},\\
 F^2A &:~\frac{-3-11b+2b^2+21b^3-9b^4}{3(1+b)^2},\\
 FA^2 &:~\frac{-13-64b-97b^2-41b^3+6b^4+9b^5}{12(1+b)^3}.
 \end{aligned}
\]
其余颜色均为零。这里 \(m=4\) 只指五体切口，未加裸实虚同斜率的项。

### 6.2　RR 的 \(m=6,7\) 在 \(n=0\) 消去

\(m=6\) 有 45 条。令腿 2 的 \((u,v)=(q,a)\)，取
\[
 u_3=x/\tau,\quad u_4=(1-x)/\tau,\qquad
 p_3=x P+\sqrt{x(1-x)\tau H}\,n,\quad
 p_4=(1-x)P-\sqrt{x(1-x)\tau H}\,n,\quad D=|P|^2 .
\]
此时 \(s_{34}=\tau H\) 指未归一边，两条关键分母的最低项为 \(1+a+q\) 与 \(\tau(D+H)\)。相对横动量给 \([\tau H x(1-x)]^h\)，\(\Sigma\) 的最低项为 \((1+a)/\tau\)。取 \(\nu=-1-6b\) 时只需迹比的 \(\tau^{-4}\) 项。把 \(x,H\) 分别作 Beta 积分，D 用 \({\cal R}\)，再作 q 与 a 的两个 Beta 积分。[逐项程序](../src/v20backfan_six.py)在整数移位下把所有 Gamma 约为一个公共因子，[有理部分](../results/v20backfan_six.json)严格为零。

\(m=7\) 有 178 条。选
\[
 (u_2,v_2)=(1/\tau,\tau D),\qquad (u_3,v_3)=((1+a)t,a),\qquad
 (u_4,v_4)=(U,\tau^2 D X).
\]
令 \(H=|\sqrt U\,e_2-\sqrt X\, e_4|^2\)。取 \(\nu=-1-7b\)，只保留 \(\tau^{-5}\) 项。先将 D 用 \({\cal R}\) 积掉，再对 a 作一次 Beta 积分。[第一步程序](../src/v20backfan_seven.py)保留尚待积分的 \(t,U,X\) 及 H 的幂。经 \(H^{-1}(1+H)^{-1}=H^{-1}-(1+H)^{-1}\) 化简，X 和相对角只出现无质量泡、单质量泡或单传播子。记 \(d=2h,\ p^2=U,\ X=k^2,\ H=(p-k)^2\)，\(F_j=\int d^dk\,X^{-j}(1+H)^{-1}\)，\(T=F_0\)。对 k 和 \(k-p\) 作两次分部积分得到
\[
 F_2=\frac{(d-3)(1-U)}{(1+U)^2}F_1-\frac{2(1-h)}{(1+U)^2}T .
\]
[第二步](../src/v20backfan_seven_reduce.py)在有理函数环中逐色求和。除共同 \(t^{2-4b} U^h\) 及对数测度，t 的分母只剩单项式和 \(1+t\) 的一次幂。纯幂的 t 积分无尺度。对 \(-1\) 极点，程序核对其[全部非零余式](../results/v20backfan_seven_reduce.json)都与 U 无关，且仅乘单质量泡或无质量泡。最后的积分正比于
\[
 \int \frac{d^d p\,d^d k}{k^2\,[m^2+(p-k)^2]},\qquad m^2\in\{0,1\}.
\]
先作平移 \(p\mapsto p+k\)，k 积分无尺度。因此整色的 \(m=7,n=0\) 留数也是零。

## 7　RR 的 \(m=5\) 与共同面

这一支在 \(n\le0\) 的原始扇上有 370 条射线。取适当的两条探测腿次序，记 \(U=\sum u_i,\ V=\sum v_i\)。有 102 条射线同时满足
\[
 (u_2,v_2)\sim(1,\tau),\quad
 (u_3,v_3)\sim(\tau,1),\quad
 (u_4,v_4)\sim(\tau,\tau^2).
\]
其余 268 条都满足 \(U\sim\tau^{-1},V\sim1\)，按 \(u_i\sim1/\tau\) 的腿有一条还是两条，分为 B 类 199 条和 C 类 69 条。

### 7.1　无尺度的 102 条

第一类分母必含 \(s_{24},s_{034}\)，不含 \(s_{14}\)，程序逐条断言。固定 \(u_4=\tau u\)，\(p_4=\tau^{3/2}k\)。在归一化后的横动量平面，唯一依赖 k 的最低阶分母是 \(s_{24}\) 的一项，正比于 \(|k-k_0|^2\)。特别地 \(s_{124}\) 的最低项是 \(v_2\)，不含 k。其它分母及测量幂任意有限阶的 Taylor 系数在 k 上只有多项式。平移到 \(k-k_0\) 后整面无尺度。这包含原扇上整数下界为 \(-1\) 的 44 条。

### 7.2　共同面的核对

[共同面程序](../src/v20backfan_five.py)在剩下的原始候选中找到 59 个二维面。没有更高阶重合。36 个由同向的 C 与 B 构成，19 个由异向的 B 和 B 构成且两条大分量腿不同。最后四个异向 B 和 B 的大分量腿相同。对最后四个，两根射线之和恰是所有外 Schwinger 坐标同时取 \(-2\)，其余坐标为零。令这些参数同乘 \(\Lambda\)。两种行列式的最高齐次度为 \(\deg Q=3,\deg P=2\)，且 \(\deg C=1\)。沿此向整数下界由
\(\Lambda^{2-3h-3-2b-\nu}\) 给出。在 \(\nu=-1-5b\) 时为 \(\Lambda^{-3}\)，相应共同轴次数为 6，不能同时留数。

对前两类，用两个尺度 \(\tau,\sigma\)。同向面可取
\[
 (u_2,v_2)=((\tau\sigma)^{-1},\tau\sigma d),\quad
 (u_3,v_3)=(\sigma^{-1},\sigma e),\quad (u_4,v_4)=(q,a).
\]
异向面改为
\((u_2,v_2)=(\tau^{-1},\tau d),\ (u_3,v_3)=(\sigma e,\sigma^{-1})\)。
[所有共同最低单项检查](../tests/v20backfan_physical.py)包括每个分母、\(\Sigma\) 及 \(1+U,1+V\)。测量横动量为三个定长向量之和。先连用两次 \(\mathcal R\)，再积 q 与 a，得到两套 Gamma 积。[有理化后的结果](../results/v20backfan_five.json)中每套的有理系数都为零，同向和异向分开也相同。故 \(\xi^{5b}\log\xi\) 的系数严格为零。

### 7.3　单极点需要一致的调节

在一条射线的大分量取向下，B 和 C 的单面分别会有对数发散。把每个积分的无穷远端独立截断不能确定单极点。先对称化交换 0、1 及旁观腿排列，这不改变原始积分。先用
\[
 \left(\frac{1+\sum u_i}{1+\sum v_i}\right)^\rho
\]
分开相反的取向。固定一般小 \(\rho\) 后，在大 u 取向用 \(\prod_i u_i^\delta\) 分开 B 与 C，大 v 取向用交换后的同式。先使 \(\delta\to0\)，再使 \(\rho\to0\)。

这里仅需为每个候选面的**最低项**指定一致的解析权。说明这一点的局部论证如下。令 \(\zeta=\nu+1+5b\)。在二重面上两个极因子原为 \(\zeta^{-1}\)，调节后成为 \((\zeta-c_i\delta)^{-1}\) 和 \((\zeta-c_j\delta)^{-1}\)。两个单面分别取留数，共同项为
\[
 \frac{F_i(c_i\delta,\delta)-F_j(c_j\delta,\delta)}
      {(c_i-c_j)\delta}.
\]
只要在共同面上的调节权相同，\(F_i(0,\delta)=F_j(0,\delta)\) 对应的共同最低项一致，二者之差就给出原共同面所需的导数。乘上 \(\xi^{-\zeta}\) 后同理恢复角对数。也可在每个局部锥把两个面上的权相加减去共同项，先把各坐标的调节单项式提出，再对余因子作此延拓。没有共同极点的面只需取调节为零时的值。上述论证先用于相反取向，再在固定 \(\rho\) 下用于同向取向，避免要求两种内层权在已经分开的面上再相等。

具体地，在异向的共同面上第一权的最低项为 \((\sigma/\tau)^\rho\)。在同向的共同面上两权最低项依次为 \((\tau\sigma(1+a))^{-\rho}\) 和 \((q/(\tau\sigma^2))^\delta\)。从 B 或 C 任一侧再取另一尺度的最低项都给出这些值。对可能产生歧义的四个同腿异向面，前节已给出严格正的整数次数。于是可以只在大 u 取向计算，另一半由交换对称性得到。被调节后，其 B、C 两条根依次在
\(\nu=-1-5b+\rho+\delta,\ -1-5b+\rho+2\delta\)。

### 7.4　C 类单极点

取
\[
 u_2=x/\tau,\quad u_3=(1-x)/\tau,\quad v_2=\tau D,\quad v_3=\tau G,
 \qquad (u_4,v_4)=(q,a).
\]
设 \(I=|p_2+p_3|^2,\ H=D+G-I\)，则
\(H=|p_2-x(p_2+p_3)|^2/[x(1-x)]\)。
大分量二腿的横动量差积分要有两个不同的中心才非零。每条候选最多在 D 或 G 中有一个负幂，交换两腿后取 D。用 \(G=H+I-D\) 展开并去掉无尺度项，汇总后只剩 \(D^{-1}H^{-1}\) 的标量项。其积分是
\[
 x^{2h-2}(1-x) I^{h-2}\mathcal R(h-1,-1).
\]
再积分 I 得第二个 \(\mathcal R\)。余下 q 的非单项分母只有 \(1+a+q\) 的一次幂。两级调节在这一步都没有改变此分母的次数。对任意共同的仿射指数 s 有
\[
 \int_0^\infty\frac{q^{s+j}}{1+a+q}\,d\log q
 =(1+a)^{s-1} B(s,1-s)\,[-(1+a)]^j,\qquad j\in\mathbb Z .
\]
[多项式核验](../src/v20backfan_fiveC.py)把分子中的 q 代为 \(-1-a\)，按 \(x,a,b\) 合并，[每个颜色的余式](../results/v20backfan_fiveC.json)均严格为零。这是在积分 x 之前的恒等式，包含会与 B 相碰的 x 端点。

### 7.5　B 类单极点

取
\[
 (u_2,v_2)=(1/\tau,\tau D),\quad
 (u_3,v_3)=(q,a),\quad (u_4,v_4)=(p,c),\quad
 g=\hat s_{34}.
\]
只有 \(D^{-1}\) 留下，径向积分为 \(\mathcal R(h-1,\nu)\) 乘 \(|p_3+p_4|^{2\Lambda}\)，\(\Lambda=b+\nu\)。对两条低腿交换后相加。[按有理函数通分](../src/v20backfan_fiveB.py)的[分母证书](../results/v20backfan_fiveB.json)表明，除了 \(FA^2\) 的
\[
 \frac{1+b}{2}\left(
 \frac{c}{(1+a)(1+a+q)}
 +\frac{a}{(1+c)(1+c+p)}\right),
\]
其余项的分母全都在 \(q,p,g\) 同缩下齐次。分子逐个单项积分，整体尺度都是无尺度纯幂。上式是交换相加的结果，取平均时还要除以二。

保留第一项。记 \(L=h+\delta,\ W=3+2\rho+\delta\)，低腿公共权除去对数测度为
\[
 (ac)^h(pq)^L\,|p_3+p_4|^{2\Lambda}(1+a+c)^{-W}.
\]
先对 p 和相对角用 \(\mathcal R(L,\Lambda)\)，产生 \(1/\Gamma(-\delta)\)。再积 c、q、a，得到
\[
 B(1-\delta,W-1+\delta)
 B(s,1-s)
 B(h+L+\Lambda,\, W+1+\delta-s-h-L-\Lambda),
 \qquad s=2L+\Lambda .
\]
一般 \(b,\rho\) 下这三个 Beta 在 \(\delta=0\) 全部正则，第一项趋于零。第二项对称。因此 \(m=5\) 的单极点也为零。

## 8　首个幂修正的高对数

对 \(y^0\) 的 RR 只剩 \(m=1\) 的单根、\(m=3\) 的至多四重根，以及第 6.1 节已积分的 \(m=4\) 单根。上述结论包括较低整数幂在 \(z^{-3}\xi^{n+mb}\) 的 Taylor 展开中带来的项。设 \(D=\partial_{\log y}\)，
\[
 P(D,b)=(D-b)(D-3b)^4=\sum_{k=0}^5 P_k b^{5-k}D^k,\qquad
 (P_0,\ldots,P_5)=(-81,189,-162,66,-13,1).
\]
已知 \(m=4\) 支只有四阶 b 极点，乘上 \(3b^5\) 后不贡献有限项。记 \(T_{p,j}\) 为 \(V_{\rm ren}+U_{\rm ren}+\text{裸 RV}\) 中 \(y^0 b^p\log^j y\) 的系数。用开区间物理和的全部维数极点为零，对 \(j\ge0\) 有
\[
 \boxed{\displaystyle
 (5+j)!\,[y^0\log^{5+j}y]\,C
 =\sum_{k=0}^{5}P_k(k+j)!\,T_{k-5,k+j}.}
\]
计算这些高对数不再需要五体未知积分。此式没有单独提供其余切口的数值。另一条独立的[五体最高联合极点](../results/v20backrr_join.json)计算只在斜率 1 和 3 上有非零值，同这里的解析消去以及斜率 4 的极点阶数一致。各切口的 Laurent 有限常数也不由这个恒等式确定。

[结果核对程序](../src/v20backfan_report.py)读取上述最高联合极点和[独立领先幂](../results/v20backrr_lead.json)，用完整的斜率及重根表展开，再按 \(\xi=y/(1-y)\) 换回 y。对最高总次数，由领先幂传入常数阶的系数是 2。余下的 \(mb\) 项和 \(\log z\) 移位都会降低总次数。对三份表分别有 \(\sum_{k=0}^5 P_k k! [b^{k-5}\log^k]=0\)，按颜色逐项检验。由此得到[独立联合极点换算](../results/v20backfan_report.json)的**裸 RR 部分**
\[
 [y^0\log^5 y]\,\mathrm{RR}_{b^0}
 =\left(\frac{41}{4},\frac{817}{80},-\frac{2297}{160},0,0,0,0\right).
\]
这一步的数值输入来自另一套已积面，未把同一留数按两种方法相加。另在 \(b=7/47\)，[未化简 Gamma 检验](../tests/v20backfan_gamma.py)把第 5 节和第 6.2 节第一组共 8,529 个不同的 Beta 乘积与提取公共 Gamma 后的有理函数比较，[最大比值偏差](../results/v20backfan_gamma.json)为 \(3.19\,10^{-58}\)。这是数值核对，精确相消仍由有理多项式完成。

复算时令 PYTHONPATH 指向 build/lib 与 src，并限制 OpenBLAS 和 OpenMP 为单线程。按次序运行以下脚本即可重建表。第一行使用最小面递归核对原有结果，另可加 --pull 从满维锥重做，耗时更长。

~~~powershell
python src/v20backfan.py
python src/v20backfan_radius.py
python src/v20backfan_raw.py
python src/v20backfan_faces.py
python src/v20backfan_patterns.py
python src/v20backfan_match.py
python src/v20backfan_uv.py
python src/v20backfan_four.py
python tests/v20backfan_check.py
python src/v20backfan_six.py
python src/v20backfan_seven.py
python src/v20backfan_seven_reduce.py
python src/v20backfan_five.py
python src/v20backfan_fiveB.py
python src/v20backfan_fiveC.py
python tests/v20backfan_physical.py
python tests/v20backfan_gamma.py
python src/v20backfan_report.py
~~~
