# 任意开角的绝对收敛 Beta 级数

目标是无质量电磁矢量流的 \(a^3,\ a=\alpha_s(Q)/(2\pi)\) 系数。使用 Born 归一，CDR，\(b=-\epsilon,\ h=1+b,\eta=3+2b\)。\(E(z)\) 是 \(dz\) 密度，\(z=(1-\cos\chi)/2\)。颜色顺序为 \(F^3,F^2A,FA^2,F^2 f,FAf,Ff^2,\kappa\)，\(F=C_F,\ A=C_A,\ f=T_F n_f\)，\(\kappa=(N_c^2-1)(N_c^2-4)(\sum e)^2/(N_c^2\sum e^2)\)。以下是精确定义全部颜色的级数和单项截断误差。全量收缩尚未完成，求和规模见末节。尤其不能用低阶部分和代替物理点值。

## 1　总式和输入

以 \(V_c\) 记 [三体双虚解析结果](v20vv.md) 的 \(b^0\) 项，已经加上三体耦合重整化。\(U_j\) 是四体树，三列依次为 \(FF,FA,Ff\)。五体树为 D，四体未重整的一圈干涉为 L。在这里 D、L 表示切口，下文的多项式另记。逐色结果为
\[
 \boxed{C_c(z)=V_c(z)+\sum_{l\in\{\mathrm{RR,RV}\}}\sum_{\omega\in l(c)}\mathcal H_{\omega,0}(z)
      +\sum_{j=1}^{3}Z_{cj}\sum_{\omega\in\mathrm{UV}(j)}\mathcal H_{\omega,1}(z)}. \tag{1}
\]
这里 \(3Z\) 的七行是
\[
 (0,0,0),(11,0,0),(0,11,0),(-4,0,0),(0,-4,11),(0,0,-4),(0,0,0).
\]
四体耦合项是 \(+\beta_0 U/b\)。[另一种四体公式](v20four_uv.md) 已把它直接化到权四的有限 GPL，可整体替换第三项。[匹配三体](v20hard.md) 已含若干实切口投影，只在另一套配对方案中使用。

有限指标 \(\omega\) 是一个带探测器的分母组、一个共同法扇的单纯锥和一个源导数分拆。[输入生成器](../src/v20input.py) 产生下表。各探测对均已映到 01，已含对的求和，不再额外乘对数。

|切口|组数|输入|分子如何取得|
|---|---:|---|---|
|RR|630|[1,128,099 条](../results/v20_RR.jsonl.gz)|五体全维迹保留所有 b 次数|
|RV|1016|[10,002 个行和测量对组合](../results/v20_RV.jsonl.gz)|1667 条非无尺度圈图各六对，原迹行、置换和反向位均保留|
|UV|39|[3,752 条](../results/v20_UV.jsonl.gz)|四体全维树 \(G_F+E_0,G_A-E_0/2,D_q\)|

[代数核](../src/v20kernel.py) 的 Family.expanded 返回 \((c,j,i,l,w,u,p,\mathcal N)\)。每条分子 \(s^m\) 化为 \((-\partial_\sigma)^m\)。取 \(k=3\) 对应 RR、RV，\(k=2\) 对应 UV，\(J=3+(k+1)b\)。[五体角核](v15gauss.md)、[树边界](v16newton.md) 和 [圈角核](v18rv.md) 给出下式，
\[
 G_k(b)[z(1-z)]^b\,w b^j(2+b)_{\downarrow i}(-\eta)_{\downarrow l}
 \int_{\mathbb R_+^d} d\log X\, X^{u+bv}\prod_{\nu\in\mathcal N}N_\nu(X;z)
          \prod_{a}P_a(X;z)^{-p_a-b q_a}, \tag{2}
\]
\[
 G_k(b)=\frac{e^{-k\gamma_E b}\Gamma(\eta)}{h\Gamma(h)\Gamma(J)}
 \begin{cases}\cos(\pi b)&\mathrm{RV},\\1/2&\mathrm{RR,UV}.\end{cases}
\]
\(P=(R,Y,D,K[,H])\)，方括号内只用于圈图。\(X\) 顺次为旁观分数比、\(y\)、外分母的正参数、圈图的 \(t_i\)。\(Y=1+y,\ K=(1+(1-z)y)T+zyV,\ H=\sum t_i\)。令 \(n=3\) 或 2 为旁观腿数，\(r=(X_1,\ldots,X_{n-1},1)^T,\ R=\sum r_i\)。有源边是
\[
 w_{ij}=\sigma_{ij}+\sum_{I\supset\{i,j\}}v_I+
 \sum_{\{i,j\}\subset M_l\triangle M_m,\ l<m}t_lt_m .
\]
\(M_l\) 是嵌套的圈掩码。记到探测腿的列为 \(a,d\)，旁观腿之间的对称矩阵是 \(L\)，对角元为零，写
\[
 A=1+\mathrm{diag}(Lr)-L\,\mathrm{diag}(r),\quad D=\det A,\quad
 T=D(1+r^Ta)(1+r^Td),\qquad
 V=R D\big[w_{01}+d^T\mathrm{diag}(r)A^{-1}a\big].
\]
零源取 \(P\)。每个 \(N_\nu\) 是 D 或 K 的一个非零源次数的系数，各有 i、l 个，次数向量之和为 m。若外分母重数为 \(d_I\)，分子权为 \(\lambda b^j\)，完全相同的源因子出现 \(r_\nu\) 次，则
\[
 w=\frac{\lambda(-1)^{|m|}\prod_e m_e!}{\prod_I(d_I-1)!\prod_{\text{不同因子 }\nu}r_\nu!}.
\]
树的 \(X^{u+bv}=(\prod_{i<n}r_i)^h y^\eta\prod v_I^{d_I}\)，圈另乘 \(\prod t_i^{1+n_i}\)；\(n_i\) 来自圈位移的分子。分母幂依次为 \(1+kb,J,i-2-b,l+\eta\)，圈另有 \(4-N+2m_\Delta+\sum n_i+2b\)，N 是圈传播子数，\(m_\Delta\) 是圈 Laplacian 的次数。圈权中的维数幂和齐次性逐项保留。[三个输入测试](../tests/v20input_check.py) 对照独立枚举和原角积分。

## 2　去奇异幂与有限多项式

对零源 \(P_a\) 的共同法扇做 [整数双描述](../src/v20fan.py) 和 [拉回剖分](../src/v20sector.py)。每个多项式的每个单项式给出一个射线集合，在这些射线上该单项式达到最小幂。逐个相交，保留按包含关系极大的集合。过程中不足 d 条射线的集合不可能给出满维锥。最后每个满维锥有共同极小单项，任一低维面都包含在相邻满维锥中。按最小编号选顶点，递归剖分不含该点的面。选面的运算仍是精确整数集合相交。

设 V 的行为单纯锥的本原射线。取 \(X_j=\prod t_i^{V_{ij}},\ 0<t_i<1\)。每个多项式单独提出各轴最低幂，向量记为 \(m(P)\)。设 \(\tilde P\) 表示余多项式，有
\[
 a=Vu-\sum_j p_j m(P_j)+\sum_\nu m(N_\nu),\qquad
 s=Vv-\sum_j q_j m(P_j).
\]
将式 (2) 积分号外因子乘 \(|\det V|\) 记为 \(c(b)\)。新的 \(\tilde P\) 在原点有正的常数，源分子只需非负系数。用森林公式，D 及其伴随矩阵的有关元素非负。K 中的 \(1-z\) 应先合并成正数再使用单项式系数。

[指数筛选](../src/v20maudit.py) 对树源使用完整的逐幂递推，对圈源使用 [保守赋值下界](v18rv.md)。所有 \(s_i=0\) 且 \(a_i\le0\) 的可能性都已排除。唯一负斜率来自每个圈图全部 t 同时趋零的 UV 方向。与原圈积分的联络采用 [先加同次分子分母](v18rv.md) 的解析延拓，起始收敛域先提高圈分母指数，再分部积分回原指数。直接把裸圈的 UV、IR 同时放在一个实 b 上求和通常没有意义。

## 3　逐项绝对收敛的多重级数

写 \(m_j=\tilde P_j(\mathbf 1),\ d_j=p_j+q_j b\)，令
\[
 H_j=1-\tilde P_j/m_j,\qquad
 \rho=\max_j(1-\tilde P_j(0)/m_j)<1.
\]
按坐标顺序对每个指数向量 r 展开
\[
 1-t^r=\sum_i\sum_{a=0}^{r_i-1}
 \left(\prod_{k<i}t_k^{r_k}\right)t_i^a(1-t_i).
\]
由此 \(H_j=\sum_l h_{jl} t^{r_{jl}}(1-t_{i_{jl}})\)，所有 \(h_{jl}>0\)。合并 \(\prod\tilde N_\nu=\sum_u W_u t^u\)。定义多指标 \(n_{jl}\ge0,\ n_j=\sum_l n_{jl},\ n=\sum_j n_j,\ \nu=\sum n_{jl}r_{jl},\ m_i'=\sum_{i_{jl}=i}n_{jl}\)。式 (1) 的每个特殊函数为
\[
 \boxed{\displaystyle
 \mathcal H_{\omega,k}=[b^k]\,c(b)\prod_j m_j^{-d_j}
 \sum_{u,\{n_{jl}\}} W_u
 \prod_j\left[(d_j)_{n_j}\prod_l\frac{h_{jl}^{n_{jl}}}{n_{jl}!}\right]
 \prod_i B(a_i+u_i+\nu_i+s_i b,1+m_i') .} \tag{3}
\]
圆括号是上升阶乘。源导数才用下降阶乘。固定泛型 b 后，这是逐指标相邻项之比为有理函数的多元超几何级数。Beta 的第二参数为正整数，可逐项按
\(B(x,1+m)=m!/[x(x+1)\cdots(x+m)]\)
精确处理。因而每项只用有限运算、Gamma、对数和 ζ 常数，所有量均由输入确定。

### 可计算尾界

取 \(r_b=1/(2\max(4,\max_i|s_i|))\)，在 \(|b|=r_b\) 上对第 i 个 Beta 的第一参数向右移动 \(A_i=(1-a_i)_+\) 次。每次产生的比值模至多 \(1+(n+1)/r_b\)，因为非正整数点的斜率非零且是整数，其余分母模至少 \(1/2\)。移位后可在 Beta 积分中按绝对值估计，权不超过 \(\prod_i t_i^{-1/2}\)。各个正系数的基元在取绝对值后仍精确拼成 \(H_j^{n_j}\le\rho^{n_j}\)。这一步对直接用有符号单项式展开 \(H_j\) 不成立。

设 \(A_*=\sum_i A_i,\ H_*=\sum_j\lceil |p_j|+|q_j|r_b\rceil\)，且
\[
 C_* \ge 2^d\sum_u W_u\ \max_{|b|=r_b}|c(b)\prod_j m_j^{-d_j}|.
\]
[majorant](../src/v20horn.py) 通过约掉外因子中 Euler 常数，再用
\(|\log\Gamma(1+x)+\gamma_E x|\le 2|x|^2/(1-|x|)\)
给出一个具体 \(C_*\)。对总次数 n 的所有项取绝对值之和再作 Laurent 系数的 Cauchy 估计，得
\[
 d_n=C_*r_b^{-k}{n+H_*-1\choose n}\rho^n
 [1+(n+1)/r_b]^{A_*}.
\]
\(d_{n+1}/d_n\) 单调不增且趋于 \(\rho\)。截到 N 后一旦 \(d_{N+2}<d_{N+1}\)，尾项至多
\(d_{N+1}/(1-d_{N+2}/d_{N+1})\)。
若 \(\rho=0\) 则零阶已足够。等式 (3) 可先对每个轴引入独立 Mellin 幂，在绝对收敛处直接证明。上述移位证明也适用于远离整数极点的任意紧集，改用其到极点的最小距离即可。这给出联合亚纯延拓，进而可以在 \(b=0\) 附近逐项取系数。任意固定内角闭子区间上可用统一的 \(\rho<1\)。不能据此把固定角尾界直接积分到两端。

## 4　求和加速与实际规模

有限次数内可以在有理数环中把 \((1-t_i)\) 再展开并合并。令 \(D(u)=\prod_j(1-uH_j)\)，\(F(u)=\tilde N\prod_j(1-uH_j)^{-d_j}\)，则
\[
 D F'=\left[\sum_j d_jH_j\prod_{l\ne j}(1-uH_l)\right]F .
\]
[递推程序](../src/v20fast.py) 用此式算 \([u^n]F\)，只保留所需的 b 阶数。逐幂积分用有理函数 \(\prod_i(a_i+\nu_i+s_i b)^{-1}\)。无须在浮点数中做高阶差分。

还可以沿保角变量 \(u=4v/[\rho(1+v)^2]\) 在零点作级数，目标 \(v_*=(1-\sqrt{1-\rho})/(1+\sqrt{1-\rho})\)。这是对**整个次数层**的重新组合。每个 \(1-uH_j\) 可写成 \((1-e^{i\theta}v)(1-e^{-i\theta}v)/(1+v)^2\)，\(\cos\theta=2H_j/\rho-1\)。取 \(v_*<R<1\)，在 \(|v|=R\) 上有 \(|u|\le W=4R/[\rho(1-R)^2]\)、\(|1-uH_j|\ge L=((1-R)/(1+R))^2\)。
令 \(D_P\) 为各分母最高总次数与 1 的较大值，\(D_N\) 为分子总次数。取 \(\delta=\min(1,L/(4W))/D_P\)。在离实方体各坐标不超过 \(\delta\) 的复邻域内，\(\tilde P_j/m_j\) 改变量至多 \(e^{D_P\delta}-1\le 2D_P\delta\)。分母改变量至多 \(L/2\)，其连续对数的模不超过 \(4\log(1/(1-R))+\log 2\)。用
\[
 \int_0^1 t^{x-1}f\,dt=\int_0^1 t^x\{(1+1/x)f-(1-t)f'/x\}\,dt
\]
在各轴移位，按 \(A_*\) 等份缩小复邻域，每次求导由 Cauchy 估计损失最多 \(A_*/\delta\)。因此新尾界是
\[
 C_* e^{D_N\delta}\left(\frac2{(1-R)^4}\right)^{H_*}
 \left[1+\frac{1+(1+\delta)A_*/\delta}{r_b}\right]^{A_*}
 r_b^{-k}\frac{(v_*/R)^{N+1}}{1-v_*/R}.
\]
[三组真实输入的比较](../results/v20mchecks.json) 中，绝对尾界 \(10^{-10}\) 的充分次数从 1761、1615、4905 降为 432、426、813。这里比较所需次数的严格上界，未实际展开这三个高维项到该次数。[另一个圈图实测](v20mellin.md) 则把角留数展开到第 800 层并同初等原函数比较。

### 实际规模和调用

[全表剖分](../src/v20cones.py) 在开角下给出下列计数。最后一列是 \(z=1/2\) 最大的 \(m_j/\tilde P_j(0)\)，因此哪怕在中点也存在很慢的原始级数。

|切口|极射线|满维锥|单纯锥|最高维数|最大质量比|
|---|---:|---:|---:|---:|---:|
|[RR](../results/v20cones_point_RR.json)|15698|220836|942746|9|15546|
|[RV](../results/v20cones_point_RV.json)|26132|357508|2555603|10|2652|
|[UV](../results/v20cones_point_UV.json)|506|1641|2942|6|294|

[总接口](../src/v20analytic.py) 中 vv_open 加 point_terms 的所有项给式 (1)。列名是 FFF、FFA、FAA、FFf、FAf、Fff、S 或 nf5。取有理 z，按零起始编号选择切口、组、单纯锥、源分拆。无选择器时使用整个有限外和。error_budget 以 \(\tau/[i(i+1)]\) 分配第 \(i\ge1\) 个外项的尾差，总和小于 \(\tau\)。对给定精度，另需提高算术精度直到所有 Arb 区间半径之和满足要求。精确数学公式中也允许实 z。

该计数在源展开**之前**已有约 350 万个单纯锥。有限多项式和级数均可直接构造，实际消耗依赖按拓扑约化及抵消。当前完成的是解析表示、幂次检查、带误差控制的求和算法和若干子和。用 v20analytic.py 求全表绝对尾界到物理精度仍代价很高。[端点和角矩](v20mellin.md) 用另一套角度无关的扇区。
