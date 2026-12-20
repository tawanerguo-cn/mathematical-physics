# 三质量三角图、盒图和五边图的裸 RV 开角级数

本节延续[单尺度与双尺度部分](v20vvbulk.md)的约定。取 \(b=-\epsilon,\ D=4+2b,\ \mu=Q\)，Born 归一，按无序对计 \(x_i x_j\delta(z-z_{ij})/2\)。以下只涉及 \(0<z<1\) 的原始四体裸圈图，不含 UV 反项或端点接触。

[原始分区表](../results/v20vvbulk_partition.json)的三个 missing 类别共 722 行，每行有六个测量对。它们和先前 945 行互斥。现已给出这 722 行全部 \(b^0\) 系数的有理点求和公式、精确张量表与可逐项复算的程序。下表最后一列只数实际做过三个开角的图，单个区域的检验没有计入。

|掩码链的相邻腿数 \(k\)|行数|联合积分维数|最小射线剖分数|同时需延拓的轴数上界|已计算三个角度或证明为零的行数|
|---|---:|---:|---:|---:|---:|
|22|22|6|2300|3|22|
|111|152|6|6768|5|4|
|112、211|208|7|16548|5|8|
|121|114|6|2400|4|0|
|1111|226|8|41968|5|4|
|合计|722||69984||38|

因此新增 38 行共 228 对的实算或精确零，和之前合计 983 行、5898 对。684 行共 4104 对还没有跑完整的开角数值求和。特别是单态 S 在本节只有求和公式、全表张量检查和选定区域的有理求和项。当前数值中的常数项依然有较大的截断变动。[983 行合并表](../results/v20vvbulk_partial_983.json)按 \(b^{-6},\ldots,b^0\) 记录七列。单态 S 行全零只表示这 983 行中没有单态图。

## 1　压缩张量和圈参数

[原始图到精确表](../src/v20vvbulk_atlas.py)以规范链 \(M_i\) 表示圈动量的每个累积偏移，\(M_0=0\)，\(M_i\) 为前 \(\sum_{j<i}k_j\) 条规范腿的掩码。记 \(s_I=(\sum_{i\in I}p_i)^2/Q^2\)，两腿时 \(s_{ij}=2p_i\cdot p_j/Q^2\)，\(s_{0123}=1\)。实际反向链为 \(M'_i=M_{N-1}\oplus M_{N-1-i}\)，其参数也同时反转。对 \(N\) 个圈传播子定义
\[
 {\cal F}=\sum_{i<j}\alpha_i\alpha_j s_{M_i\oplus M_j},\qquad
 L_i=\sum_{r:\,i\in M_r}\alpha_r,\qquad
 U=\sum_{i<j}s_{ij}L_iL_j,\qquad V_i=-\sum_{j\ne i}s_{ij}L_j .
\]
这里 \(U,V\) 中的 \(i,j\) 是末态腿，\(\mathcal F\) 中是圈参数。反向链在计算 \(L_i\) 时仍保留实际方向。

设原圈分子的幂为 \((e,B_0,\ldots,B_3)\)，下降 \(m\) 次再做一次 Laplacian。令 \(e\mapsto e-1\) 的系数为 \(e(e-1+D/2+\sum_i B_i)/(m+1)\)，令 \(B_i,B_j\) 同时各减一的系数为 \(s_{ij}B_i B_j/(m+1)\)。所有层都保留。令 \(u=N-2-m\)，平移后每项的形式为
\[
  q(b)\prod_{I}s_I^{P_I}U^{e}\prod_i V_i^{B_i}{\cal F}^{-u}.
\]
[精确表](../results/v20vvbulk_atlas.json.gz)中的 154782 个 \(q(b)\) 已含下降因子、原始图分数、\(D\) 的多项式、\(-(-b)_u\) 和标号平均的 \(1/4\)。这里 \(u\ge0\)。把不同圈参数标号的规范链图像求和，每个图像还要在其稳定子内求和，合起来正好是 \(S_4\) 的 24 个排列。对全部测量对求和时，两次角图的折叠合计除以四。程序没有假设单幅图有交换对称性。若固定某个测量标号，不能直接使用这套压缩。

四体相空间及圈图公共因子为
\[
 {e^{-3\gamma_E b}\cos(\pi b)\Gamma(1-b)\over
 b(1+b)\Gamma(1+2b)}
  (\Delta {\cal F})^b .
\]
这是从 \(\Gamma(u-b)=(-b)_u\Gamma(1-b)/(-b)\) 得来。保留 \(m=1\) 的 UV 单极很重要。每个相空间图的 \(1/\pi\) 另行处理。

### 两类盒图先精确积一维

\(111\) 和 \(121\) 中只有两组之间的圈参数乘积出现在 \({\cal F}\) 里。令
\[
 (\alpha_0,\alpha_1)=\tau(a_0,a_1),\quad
 (\alpha_2,\alpha_3)=(1-\tau)(a_2,a_3),\quad
 a_0+a_1=a_2+a_3=1 .
\]
于是 \({\cal F}=\tau(1-\tau)F(a)\)，单纯形测度给出 \(\tau(1-\tau)\)。对次数 \(r=2e+\sum_i B_i\) 的平移项作齐次展开
\[
 U^e\prod_iV_i^{B_i}=\sum_{i=0}^r P_i(a)\tau^i(1-\tau)^{r-i}.
\]
每项精确乘上 \(\mathrm B(2+i-u+b,\,2+r-i-u+b)\)。程序把
\[
 \frac{b\,\mathrm B(2+i-u+b,2+r-i-u+b)\Gamma(1+2b)}{\Gamma(1+b)^2}
\]
展开为有理系数，将 \(\Gamma(1+b)^2/[b\,\Gamma(1+2b)]\) 提入公共因子。两个参数都趋零时 Beta 只有单极。其它三类图保留 \(F={\cal F}\)，实际积分的圈维数为 \(N-1\)。

## 2　联合分区与精确幂次

相空间复用[四体测量的 image4](../src/v20four.cpp)。原坐标的密度为 \(I.w\,d\log X\,d\log Y\,d\beta\,dr\)。在联合分区中使用 \(d\log r\)，所以实际密度必须额外乘 \(r\)。[有理实现](../src/v20vvbulk_series.py)以 \(t_0\) 参数化
\[
 z=\frac{4t_0^2}{(1+t_0^2)^2},\qquad \sqrt{1-z}=\frac{1-t_0^2}{1+t_0^2}.
\]
这样对于有理的 \(t_0\)，提出 \(1/\pi\) 后角图的测度、质量和 \(\Delta\) 在任一有理内点都是有理数。

令新变量为 \(U_0,V_0,r,\beta\)，前两个变量的范围为单位区间。每种情形另有两种未测腿取向。
* 图 0 至 3 取 \(Y=V_0,\ X=U_0/2\) 或 \(1-U_0/2\)。
* 图 4 依次取 \((X,Y)=(U_0/2,V_0),(1-U_0/2,V_0/2),(1-U_0/2,1-U_0V_0/2)\)，最后一个再交换 \(X,Y\)。
* 图 5 取 \(X=U_0,\ Y=V_0/2\) 或 \(1-V_0/2\)。

共 28 张图。写 \(x,y,h,r_0\) 为相应的幂向量，分别跟踪小 \(X\)、小 \(Y\)、\(H=1-m\) 和 \(r\)。图 5 的 \(X\) 不控制小质量，故 \(x=0\)。令 \(\theta=[\mathrm{sector}\ge4]\)，\(i=(1-\theta)(1-\mathrm{rev})\)，\(j=(1-\theta)\mathrm{rev}\)。六个两腿质量的幂向量依次为
\[
 2h+r_0,\quad h+2x+2iy,\quad h,\quad h+r_0+2x+2jy,\quad h+r_0,\quad 2x+2\theta y .
\]
去掉坐标单项式后，余下因子在每张闭图上有正的上下界，固定 \(0<z<1\)。角密度的幂为 \(5h+3r_0+4x+2y+\mathrm{Jac}\)，\(\mathrm{Jac}\) 还计入 \(X,Y\) 上半区和图 5 的 \(X\)。\(\Delta\) 的幂为 \(4h+2r_0+4x+2y\)，且图 1、3 以外另有 \(\beta^2\)。图 0、1 的 \(R=0\) 上角点只出现带正幂的对数，下文给出处理。

每个单纯形内取最大参数为基准，其余比值 \(w_i\in[0,1]\)。归一参数为 \(a=(1,w_1,\ldots)/(1+\sum_i w_i)\)，测度为 \(\prod_i a_i\prod_i' d\log w_i\)，星号略去基准。两组盒图则每对单独处理。把前述三个正变量和全部 \(w_i\) 记作 \(v\)，取
\[
 v_j=\prod_l t_l^{T_{lj}} ,\qquad 0\le t_l\le1 .
\]
对每种需要的三腿质量与 \(F\) 的单项式指数集合 \(S\)，指定某个 \(a\in S\) 为最小者，约束 \((e-a)\cdot T_l\ge0\) 对所有 \(e\in S\) 同时成立。正系数保证不会有最低项抵消。按所有这些约束的交锥剖分后，三腿质量和 \(F\) 也变成单项式乘严格正的光滑函数。

[最小射线算法](../src/v20vvbulk_fan.py)逐条求交，保留满足新不等式的旧射线，用相邻且分居两侧的边生成新射线，再对极射线作拉式剖分。所有算术是整数。对非单纯锥的邻接判断检查两条边共同饱和的面里是否还含第三条边。[检验程序](../tests/v20vvbulk_fan_test.py)既检验每个支持集上有一个单项式在全部射线上同时最小，也逐组检验
\[
 \sum_T \frac{|\det T|}{\prod_l\sum_j T_{lj}}=1 .
\]
这是将常数函数按 \(dv\) 积分的体积恒等式。各最小者的严格不等式内区间互斥，拉式剖分的子锥内区间也互斥。[原递归分区](../results/v20vvbulk_cube_check.json)中五边图需要 116204 个子锥，最坏幂为 −8。[最小射线分区](../results/v20vvbulk_fan.json)把它减到 41968 个，最坏幂为 −4。三质量三角图的快速 C++ 截断沿用早先的 2352 个锥，精确 Bernstein 求和与盒图快速程序采用新剖分。

令 \(W,V\) 分别表示含 Jacobian 的对数测度幂和 \(\Delta F\) 幂，\(g\) 为 \(F\) 的幂，\(h_I\) 为质量幂。按每条射线取 \(L_i,U,V_i\) 中单项式的最小幂 \(l_i,c,c_i\)，则
\[
 L=W+\min_{\rm terms}\left(\sum_I P_Ih_I+ec+\sum_iB_i c_i-u g\right),\qquad
 d=\max(0,1-L).
\]
取最小只作为保守界，允许同阶项消去。若某轴 \(d>0\)，[逐轴检验](../results/v20vvbulk_series_test.json)确认 \(V>0\)。因此可以先在足够大的 \(\mathrm{Re}\,b\) 做绝对积分，再用以下有理矩延拓。所有拓扑最多五条轴需延拓，最坏 \(d=5\)，\(\sum d\le15\)。相空间图内的各阶 Laurent 系数由程序各自保留至足以构造常数项的阶数，不需要假设某一色的高阶极点预先相消。


## 3　可证明收敛的系数求和

[级数程序](../src/v20vvbulk_series.py)提供有理求和项、任意一个求和项的 Laurent 系数及逐级生成器。以下包含所有角图和圈参数，无任何剩余积分。令 \(\kappa=1\) 指两类已积去 \(\tau\) 的盒图，其它为零。加入 \(\beta\) 轴，该轴 \(d=0\)，斜率为上述 0 或 2。对图 0、1 再令每条新轴
\[
 t=1-(1-u)^\lambda,\qquad \lambda=3+\sum d .
\]
其余图取 \(\lambda=1\)。令 \(w\) 为以 \(d\log v\,d\beta\) 计、已提出 \(1/\pi\) 的角密度，包括 \(r\) 和分区 Jacobian。令 \(P_c(b)\) 为颜色 \(c\) 的约化表在该点求和，已含 \(F^{-u_{\rm loop}}\)，指标 \(u_{\rm loop}=N-2-m\)。在各轴同阶 \(n\)，选内点 \(u_j=(i_j+1)/(n+2)\)，\(0\le i_j\le n\)。定义
\[
 D_*=\frac{\Delta F}{\prod_j u_j^{V_j}},\quad
 P_* =|\det T|\,w\left(\prod_i a_i\right)
 \frac{\prod_j t'_j(u_j)u_j^{d_j}}{\prod_{j\ne\beta}t_j(u_j)}
 P_c(b).
\]
分母不含 \(\beta\)，因为 \(\beta\) 是普通测度。对 Bernstein 基函数精确使用
\[
 M(n,i,d,a;b)=b^{[d>0]}{n\choose i}
 \frac{(n-i)!}{\prod_{j=i+1}^{n+1}(j-d+ab)} .
\]
这是 \({n\choose i}u^i(1-u)^{n-i}\) 对 \(u^{-d+ab}\,du\) 的矩乘上相应的 \(b\)。每个求和项为
\[
 b^{-s}\frac{e^{-3\gamma_E b}\cos(\pi b)\Gamma(1-b)\Gamma(1+b)^{2\kappa}}
 {\pi(1+b)\Gamma(1+2b)^{1+\kappa}}\,
 D_*^b\,P_*\prod_jM(n,i_j,d_j,V_j;b),\qquad
 s=1+\kappa+\#\{j:d_j>0\}.
\]
求和取每张图、标号、锥、所有多重指标的合计 \(S_n\)。每一阶 Laurent 系数的答案是
\[
 [b^k]\left(S_{n_0}+\sum_{r\ge0}(S_{2^{r+1}n_0}-S_{2^rn_0})\right).
\]
取 \(k=0\) 得开角常数。在有理 \(t_0\) 上，每个有限项只含有理数、对数、\(\pi\) 及整数 zeta 值。对一般 \(z\)，按上式用实 \(t_0\) 代入即可。参考实现用 python-flint 的有理算术，对无理 \(t_0\) 可在固定内角用有理数取极限。

### 为何可以将 Laurent 提取放进极限

提出所有单项式后，各分母均为非零光滑函数。唯一还需考虑的退化是角图 0、1 的 \(R=0\)。写 \(R=R_{\rm small}(1-\prod t_j^{m_j})\)，其中小坐标部分已在幂次表里提出。剩余角点对数至多以 \(u_R\log^h u_R\) 出现，\(u_R=1-\prod t_j^{m_j}\)，因为角 Jacobian 含一次 \(R\)。在 \(u_R=0\) 附近，\(u_R\) 与 \(\sum_{m_j>0}(1-u_j)^\lambda\) 同阶，任意总阶 \(l<\lambda\) 的导数至多为常数乘 \(u_R^{1-l/\lambda}(1+|\log u_R|^h)\)。因此每一阶余项都具有至 \(\sum_jd_j+2\) 阶的混合连续导数。不存在该角点的图无须再展平。

对 \(d>0\) 的一个变量减掉零点处至 \(d-1\) 次的 Taylor 多项式，余项除以 \(u^d\) 仍有界。被减去的各项只给出分母 \(j+1-d+ab\)。所以乘 \(b\) 后，每个 Laurent 系数是该轴 \(C^d\) 范数上的有界线性泛函。对其余变量重复，\(\int_0^1|\log u|^hdu=h!\) 保证这些系数只需上述混合导数控制。

内点 Bernstein 算子取值于 \((i+1)/(n+2)\)。其 \(l\) 阶导数是 \(n!/(n-l)!\) 乘 \(l\) 次前差分的 Bernstein 平均。由差分的导数积分表示、\(\frac{n!}{(n-l)!(n+2)^l}\to1\)及连续导数的一致连续性，所有需要的混合导数均一致收敛。上述有界泛函遂可交换极限和系数提取。还可以得到固定内角、逐 Laurent 阶的 \(O(1/n)\) 界。对任意所需的混合导数，差分的积分表示把逼近写成该混合导数在各轴独立取随机点后的平均，再乘 \(1+O(1/n)\)。每个取样位置是一个二项随机变量、至多 \(l\) 个单位区间上的均匀随机变量与常数 1 之和，最后除以 \(n+2\)。其相对目标点的均值偏移为 \(O(1/n)\)，二阶矩为 \(O(1/n)\)。Taylor 展开到一阶，余项由额外两阶导数的上界控制，得到所称估计。相应的二倍阶差分级数逐阶绝对收敛。这里没有算出常数，也没有把 Bernstein 的渐近界用于不同的快速截断。Bernstein 形式主要用于精确表示，实际角度表使用更快的 Legendre 矩。

## 4　FFf 的完整图范围与三质量三角图

[颜色检查](../tests/v20vvbulk_box_test.py)在原始分数、独立的 \(D\) 幂和未下降的圈幂上逐项合并。FFf 共 39 行、234 个测量对。前一批已有 12 行孤立腿、9 行单尺度、6 行双尺度。余下 12 行有下列恒等式。

* \(111\) 盒图的四行及五边图的四行，规范链标号合并后每个系数都为零。这一步发生在圈积分和 \(b\) 展开之前。
* \(112,211\) 非零部分仅剩原始 RVq 的第 283、284、296、297 行，以零为首行。FAf 同拓扑四行的 2092 个原始单项系数逐个等于 FFf 对应项的 \(-1/2\)。该比例只对这四行成立。
* 有了这个结果，FAf 还剩 \(111\) 的四行、\(121\) 的两行与五边图的四行。其余颜色各自独立，不能由该比例推断。

[FFf 盒图程序](../src/v20vvbulk_box.py)将平移后的分子按 \(\sum\alpha_i=1\) 齐次化到三次，并将 \(m=1\) 项乘 \(F\) 后与 \(m=0\) 项共用分母
\[
 F^2=(\alpha_0\alpha_2 s_{01}+\alpha_1\alpha_3s_{123}+\alpha_0\alpha_3+\alpha_2\alpha_3s_{23})^2 .
\]
得到 1250 个非零单项式，系数均有一个 \(b\) 因子，可与 \(\Gamma(-b)\) 的极点相消。[两点有理检查](../results/v20vvbulk_box_test.json)逐个 \(b\) 系数与未展开张量表相等。[快速程序](../src/v20vvbulk_box.cpp)使用该盒图的 16548 个锥，最多三条带极点的轴，因此这四行的 \(b^{-4}\) 系数严格为零。

[三质量三角图](../src/v20vvbulk_cube_build.py)的平移分子按相同方法齐次化到二次，\(m=1\) 项乘 \(F\) 后共用分母
\[
 F=\alpha_0\alpha_1 s_{01}+\alpha_1\alpha_2s_{23}+\alpha_0\alpha_2.
\]
仅 FFF、FFA 有贡献。[快速程序](../src/v20vvbulk_cube.cpp)使用 [前一批的 Mellin–Legendre 矩](v20vvbulk.md)，将 \(d=3\) 轴分成 \([0,0.2]\) 与 \([0.2,1]\)，\(d=1\) 的极点取面用 \(10^{-6}\) 的内点近似。[三角度表](../results/v20vvbulk_cube_angles.json)保留三阶、四阶及其差。\(z=1/2\) 的 FFF 常数分别约为 1054.79、1098.66，FFA 分别约为 −268.06、−166.59。最低非零极点的变化小得多。[逐 \(b\) 幂的检查](../results/v20vvbulk_cube_poles.json)表明，分子的常数项最多两轴同时需要延拓，所有高次项最多三轴。加上 \(\Gamma(-b)\) 的单极，\(b^{-4}\) 仍严格为零。程序没有手动清零，数值残差为 \(10^{-12}\) 量级。

[盒图与 FFf 整色表](../results/v20vvbulk_box_angles.json)的 FFf_sum 已加[前一批结果](../results/v20vvbulk_partial.json)中相同角度的 FFf 列。七列从 \(b^{-6}\) 到常数，最前两列保留旧计算的数值消去检查。该表全为裸 RV，不包含任何实实、虚虚或四体 UV。全图有限项的可信度受盒图的截断控制，尚不宜带入高精度总和。

[中点加密](../results/v20vvbulk_box_refine.json)使用四阶、\(d=3\) 左段九阶。盒图常数在二、三、四阶依次为 5568.81、3374.29、3141.91。三阶到四阶仍变动 232.37，占四阶结果的 7.4%。加前一批的中点结果，裸 FFf 的四个系数为
\[
 -7.27016\, b^{-3}+105.318\, b^{-2}-823.097\, b^{-1}+4806.98 .
\]
这些数字用于标识本次截断，不是已认证的有效位。相应盒图的最高极点从三阶到四阶变化 0.0505。\(z=1/4,3/4\) 只做了二、三阶，可靠性更低。合并表采用每个点已有的最高阶。对完全单独的裸切口，不能由极点抵消条件代填常数。

### 独立检验

1. [全图维数检验](../tests/v20vvbulk_atlas_test.py)重新读入所有 722 行，按原标号在 \(D=10\) 计算平移后的圈矩，使用 \(U=\sum_r\alpha_r s_{M_r}-{\cal F}\)。两类配对盒图把 \(\tau\) 保留成多项式直接积分，其余取内部有理参数。与压缩表及 Beta 公式按拓扑和颜色比较，[全部 25 组](../results/v20vvbulk_atlas_test.json)有理残差为零。单个维数的检验不能独立决定整个 Laurent 展开。
2. [三质量整单纯形检验](../tests/v20vvbulk_cube_test.py)另外在 \(D=8\) 对两个事件直接积原表的整个圈单纯形，和三个规范图像及稳定子平均后的齐次表达式[有理数相等](../results/v20vvbulk_cube_test.json)。
3. [精确求和项检验](../results/v20vvbulk_series_test.json)逐轴检查实际约化后的 69984 个锥，并以二项展开独立检查每个 Bernstein 矩。对五类拓扑各选一个完整求和项，[复圆周提取](../results/v20vvbulk_series_local.json)和解析系数的最大缩放差小于 \(2.1\times10^{-74}\)。这仅检验局部求和项，不是全谱误差。
4. [独立泡图基准](../tests/v20vvbulk_cube_bubble.py)把已知的 Fff 连通泡图 RVq 第 315 行从头作为带圈参数的图处理，比较独立 Fff 全色减去孤立腿的结果。它检查联合 Jacobian、整体符号和维数因子。调试时发现由 \(dr\) 转换到 \(d\log r\) 漏乘 \(r\)，当时中点五阶截断的 \(b^{-2}\) 值约 34.99。已在共同程序修正并重新计算正式表。[修正后的结果](../results/v20vvbulk_cube_bubble.json)在七阶得到中点 \(1.55243\)，参考 \(1.55352\)，三个角度常数的最大绝对差约 2.65。该检验也显示有限阶联动截断存在明显误差。


## 5　复算

以下在项目根目录用 PowerShell。依赖 python-flint、NumPy、mpmath 及 g++。三质量、盒图及泡图基准的快速角度程序使用 SIMD，每个程序只有一个工作线程。正式结果和精确表在 results 下，编译生成文件放在 build/v20vvbulk 下。

~~~powershell
$env:PYTHONPATH="$PWD\build\lib;$PWD\src"
$env:OPENBLAS_NUM_THREADS=1
python src/v20vvbulk_atlas.py
python src/v20vvbulk_check.py
python tests/v20vvbulk_fan_test.py
python src/v20vvbulk_cube.py 22
python tests/v20vvbulk_cube_test.py
python tests/v20vvbulk_cube_poles.py
python tests/v20vvbulk_atlas_test.py
python tests/v20vvbulk_series_test.py
python tests/v20vvbulk_series_local.py
python src/v20vvbulk_cube_run.py
python tests/v20vvbulk_cube_bubble.py
python src/v20vvbulk_box.py
python tests/v20vvbulk_box_test.py
python src/v20vvbulk_box_run.py
python tests/v20vvbulk_box_refine.py
python src/v20vvbulk_983.py
~~~

不需要重建张量表即可读取选定求和项。以下返回五边图某个有理求和项的系数，首幂取自 shift。若要求某级的完整 \(S_n\)，去掉 limit 并按各项的实际幂相加。参考实现按有理数逐项处理，规模随 \(n\) 和维数迅速增大。只跑一个求和项不等于该级已经全部求和。

~~~python
from v20vvbulk_series import Q, analytically_sum, coefficients
p = next(analytically_sum((1,1,1,1), Q(1,3), n=5, limit=1))
print(p['shift'], coefficients(p))
~~~

一般内角的快速截断调用如下。三质量部分返回 FFF、FFA 两行，每行 \(b^{-4},\ldots,b^0\)。box 只返回 FFf 的四行盒图贡献。最后一行才调用此前的孤立腿、单尺度及双尺度求值器取得这一颜色的全部裸 RV，因而明显较慢。整色输出保留七列。

~~~python
from v20vvbulk_cube_run import evaluate as three_mass
from v20vvbulk_box_run import box, evaluate as full_FFf
tri = three_mass('0.5', n=4, extra=8)
box_only = box('0.5', n=3, extra=8)
full = full_FFf('0.5', n=3, extra=8)
~~~

程序的射线选取后来改为显式传入，数值表保留最初运行的代码哈希。[独立重建检验](../results/v20vvbulk_provenance.json)核对两套 C++ 张量核、分区输入和角度几何头文件在该改动前后逐字节相同。
