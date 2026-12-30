# 平衡四体面的 \(\chi\) 极点检验

这里检验[平衡四体积分](v20backr1s.md)的辅助调节参数 \(\chi\)。测量腿为 0、1。记 \(A=1-X,\ D=1-Y,\ V=1-t\)。六条归一边依次为
\[
 S_{01}=AD,\quad S_{02}=AYV,\quad S_{03}=AYt,\quad
 S_{12}=DXt,\quad S_{13}=DXV,\quad S_{23}=XY.
\]
其余质量 \(S_7=AV+Dt,\ S_{11}=At+DV,\ S_{13\ {\rm mask}}=Y,\ S_{14\ {\rm mask}}=X,\ S_{15}=1\) 均以十进制掩码索引。

## 赋值和粗下界

将三个外变量各分成 0、1 端图。在每张图以 \(r_X,r_Y,r_t\ge0\) 记相应端的小量赋值，\(e_X\) 在 X 取 0 端时为 1，在 1 端时为 2，\(e_Y\) 类似。取 \(\beta_0=1\) 作圈参数的投影坐标，在作赋值后以 \(\min v_i=0\) 归一圈赋值 v。记 \(q_m\) 为质量 \(S_m\) 的赋值，
\[
 f=\min_{i<j}(v_i+v_j+q_{M_i\triangle M_j})
\]
只取非零弦，N 为圈参数数目。原始迹的 Laplacian 次数为 d，边幂为 a，圈位移幂为 \(\nu\)。则每条射线上的 dlog 指数恰为 \(k+b(f+\chi h)\)，其中
\[
 \begin{aligned}
 h&=e_Xr_X+e_Yr_Y+r_t,\\
 k&= (2e_X-1)r_X+(2e_Y-1)r_Y+r_t+\sum_i v_i
 -(N-2)f-\sum_{I\in E}q_I\\
 &\quad +\sum_{i<j}a_{ij}q_{ij}+\sum_i\nu_i v_i+d f .
 \end{aligned}
\]
第一行整数项加外分母给出与分子无关的下界。若 \(h=0\)，所有 X、Y、t 赋值均为零，圈端的正幂或非零 b 斜率只会给 b 的极。取一般 b 时，能产生固定 \(\chi\) 极点必须有 \(h>0,\ k\le0\)，取 \(-k\) 次 Taylor 项给 \(\chi=-f/h\)。

[候选程序](../src/v20backr1s_chi.py)同时放入 \(\sum\beta_i,F,S_7,S_{11}\) 四个多项式以及三条外变量正向约束。选择性加入 \(S_7,S_{11}\) 的程序再按每个原始族核验。其余外质量均为单项式乘单位，不改变公共法扇。正系数保证主面上没有内部相消。全部 1016 族、八张端图所得候选只有
\[
 \chi=0,-1,-2,-1/2,-1/3,-2/3,-1/4 .
\]
末四个值都要求至少一条测量腿为软。按每个族和每个有向缩放去重，\(-1/2\) 的方向是 \(A\)、\(D\) 或两者同时缩放，\(-1/4\) 要求 \(A,D\) 同轴。另两个值要求 \(A\) 或 \(D\) 与 \(t\) 或 \(1-t\) 同轴。

## 逐行分子检验

[原始分子筛选](../src/v20backr1s_chisel.py)调用 loop_terms 的完整幂，在上述候选射线上逐项计算 k，不截断 b。令 L 为同一轴、同一颜色、同一原始族尚可能有极的项中 d 的最大值，P 为 \(2d+|\nu|\) 的最大值。记 \(H=\sum\beta_i\)，把 \(\Gamma(N-2-L-b)F^{2-N+b}H^{N-4-2b-P}\) 提为公共因子。剩余的分子是
\[
 \sum_{a,\nu,d,j} w\,b^j(N-2-L-b)_{L-d}
    S^a\beta^\nu F^d H^{P-2d-|\nu|}.
\]
对某条射线取一条赋值为 1 的外变量为 \(\tau\)，另一自由变量除以相应的 \(\tau\) 幂；将 \(v_i=0\) 的一个 \(\beta_i\) 置 1，余下的角与圈系数留作独立变量。由于齐次性，式中各项的 \(\tau\) 赋值差正是 k 之差。各 \(S,F,H,\beta\) 先提自身 \(\tau\) 次数，[精确程序](../src/v20backr1s_chicure.py)再计算从 \(k_{\min}\) 到零的所有 Laurent 系数。若这些多项式都恒零，则公共分母的单位 Taylor 不能带来新极。

## 已核对的结果

[多重度检查](../src/v20backr1s_chiorder.py)逐族只纳入实际外分母。对目标极点优先用非候选射线作拉式剖分，论证与[三重极完整性](v20backrad_rv.md)相同。当公共面内还有非候选射线时，同面候选在这种剖分中不可能全部同时出现。[结果](../results/v20backr1s_chiorder.json)给 \(0,-1\) 至多三重，\(-2,-1/3,-2/3\) 至多一重。

- 负四分之一在原始分子幂筛选后即无记录。负二分之一只剩三个轴共 456 条，按轴合并时恒零。
- 负三分之二有 40 个族色组合的整数零阶分子不为零。在 \(1-X=\tau,\ t=\tau r/(1-y),\ Y=y\) 或其对称图上，主圈多项式为
  \(\beta_0\beta_{n-1}yr/(1-y)+z\sum_{i\in I}\beta_i\)，其中 z 为唯一缩放节点或不存在。先积 z，再用 Dirichlet 公式对其余单纯形积分。[程序](../src/v20backr1s_mix2.py)给出 [40 项之和](../results/v20backr1s_mix2.json)在纵向单项式上逐项为零。
- 负二的 193 个方向见[独立核验及结果](v20backr1s.md)。

## 未解决的负三分之一冲突

**本节只记录诊断，不能作为物理系数使用。** [筛选结果](../results/v20backr1s_active.json)显示，负三分之一剩 151 个族色组合，合并后负整幂均消失。按上述 \(\tau,r,y\) 取向，记 \(D=1-y,\ P=1+r,\ d=b/3\)。在 \(\tau^0\) 上外权是 \(D(yrD)^{-d}\,dy\,dr\)，另有 \(1/(3b)\) 及[原始归一化](v20backr1s.md)。这里 \((1-X)^2\) 之外的 \((1-X)^{2\chi b}\) 全部参加调节。

[混合面分子](../src/v20backr1s_mix.py)把所有圈参数保留为齐次坐标。[符号分部积分](../src/v20backr1s_ibsym.py)以 \(F=\alpha^TS\alpha/2,\ H^T\alpha=1\) 为截面。令 \(I_a^\nu=\Gamma(\nu)\int\alpha^a F^{-\nu}\)，针对此截面有
\[
 \begin{pmatrix}S&H\\H^T&0\end{pmatrix}
 \binom{(I_{a+e_i}^{\nu})_i}{(N+1+|a|-2\nu)I_a^{\nu-1}}
 =\binom{(a_i I_{a-e_i}^{\nu-1}+\mathbf1_{a_i=0}\,I_{a,\operatorname{pin}i}^{\nu-1})_i}{I_a^\nu}.
\]
所得 [23 个标量项](../results/v20backr1s_ib.json)已保存。取 \(b=2/17,y=2/5,r=7/9\) 反序消元时标量表中个别项不同，标量表中有 \(B_a+E_a=C_a\) 的额外线性关系。尚应对所有差项作显式复核，尤其无外投影权的圈参数在无穷端的处理。

[末端程序](../src/v20backr1s_red.py)提出 \(\Gamma(1-b)\mathrm B(b,b)\)，泡给 \(-p^b/[2(1+2b)]\)。令
\[
 E_a=\int_a^{1+r}\frac{z^{b-1}}{ar+(1-a)z}dz,\quad
 C_a=\int_0^r\frac{z^{b-1}}{ar+(1-a)z}dz,\quad B_a=C_a-E_a.
\]
其中 \(a=y,1-y\)。\(C_a\) 与仅含 \(r^b\) 的泡乘 r 的 Laurent 多项式时用无尺度规则。再用
\[
 r\partial_r E_a=(b-1)E_a+\frac{a^{b-1}-(1+r)^{b-1}}{r+1-a}
\]
化至移位 Beta 和
\(I(y)=\int_0^\infty r^{-d}(1+r)^{3d}/(r+y)\,dr\)。置
\[
 J=\mathrm B(-d,-2d),\quad
 K=(yD)^{-d}I(y)-\mathrm B(1-d,d)(y/D)^{-2d}.
\]
由 \(yD K'=d[J(yD)^{-d}-2K]\) 把结果规约到 \(\int K\,dy/y\) 和 \(J\mathrm B(-d,-d)\) 两项。两者之比据端点展开为 \(1/2+O(d^2)\)。[诊断表](../results/v20backr1s_diagnostic.json)给出两项的有理系数以及候选 \(b^{-4}\) 的 FFA、FAA 值 \(15/8,-75/32\)。它们与另一条大 \(\chi\) 展开的一致性要求冲突，尚不能据此判断额外单极究竟是否消失。

**复算入口。** 在现有缓存上先运行 src 下的 v20backr1s_ibsym.py，再运行 v20backr1s_red.py。v20backr1s_ib.py 可在一般有理点直接检查分部积分。若从头核对，依次用 v20backr1s_chi.py、v20backr1s_chisel.py、v20backr1s_chicure.py 和 v20backr1s_mix.py。另一个待核查的地方在硬主部。按 [完整候选表](../results/v20backr1s_chi.json) 的行号读 [逐色真实下界](../results/v20backr1s_chifloor.json)，再用 genuine 排除人工细分，\(\chi=0\) 仍有 49 条测量软与 t 同时取端的候选，\(\chi=-1\) 还有 155 条混合和 54 条单测量软候选。这些仅是整幂下界，尚未确认积分非零。

