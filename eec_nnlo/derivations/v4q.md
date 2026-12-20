# 四夸克裸实虚核及两个四体通道的全维一圈约化

这里有两个可分开复算的结果。第一部分给出 \(q\bar q Q\bar Q\) 矢量流的 CDR 圈树干涉。第二部分把这个核和 [双胶子核](v4g.md) 的圈积分约至原维泡、原维三质量三角及升两维的盒、五边形。在一般有理相点上，系数为 \(\mathbb Q(\epsilon)\) 中的精确数。保留这些系数至所有阶，另给出固定非奇异相点到有限阶的对数、二重对数求值。还需完成未分辨外部相空间的积分与各切割、反项组合，才能得到物理的 EEC 系数。

## 一、图、色迹与分母

采用 [项目约定](conventions.md)，\(F=C_F,\ A=C_A,\ f=T_F n_f,\ K=p_3+p_4,\ q=\sum p_i,\ q^2=1\)。四个外动量依次是夸克、反夸克、夸克、反夸克，均出射。电流矢量指标收缩 \(-g\)，内部为 Feynman 规范。所有自旋迹按 \({\rm tr}(1)=4\)，所有动量和指标均在 \(D=4-2\epsilon\) 维操作。圈测度取 \(d^D\ell/(i\pi^{D/2})\)，传播子带 \(+i0\)。

[生成器](../src/v4q_kernel.py) 从夸克向反夸克写有序顶点。若顶点出射 \(k_1,\ldots,k_m\)，则第 \(j\) 条费米子传播子的动量为 \(p+\sum_{i\le j}k_i\)，分子保留其符号。树的初级线为 \((K,-q)\) 或 \((-q,K)\)，次级线为 \((-K)\)。\(O=T^a\otimes T^a\) 的指标 \(a\) 求和。

|档案标签|图数|操作|颜色|
|---|---:|---|---|
|primary|8|在有序初级线的空隙 \((0,1),(0,2),(1,1),(1,2)\) 间插入 \(\ell,-\ell\)|若跨过 \(K\) 为 \((F-A/2)O\)，否则 \(FO\)|
|secondary|2|跨次级线上的 \(-K\) 插入同一对胶子|\((F-A/2)O\)|
|parallel、reverse|6|初级线发射 \(\ell,K-\ell\)，任一空隙插入光子。次级线按同序或逆序吸收|\(T^aT^b\otimes T^aT^b\) 或 \(T^aT^b\otimes T^bT^a\)|
|tripleq、tripleQ|5|初级或次级线的两个出射胶子汇入三胶子顶点|\(AO/2\)|
|glue、ghost、quark|6|在 \(K\) 上分别加胶子、鬼、夸克自能|\(AO,AO,fO\)|

外腿自能及四胶子蝌蚪无尺度。光子接闭合夸克三角时，两方向有相反的矢量流符号，色迹 \({\rm tr}(T^aT^b)={\rm tr}(T^bT^a)\)，故和为零。三胶子顶点的三条全出射动量为 \(-\ell,\ell-k,k\)，其中 \(k=K\) 或 \(-K\)。取
\[
V_{\alpha\beta\gamma}(r,s,t)
=g_{\alpha\beta}(r-s)_\gamma+g_{\beta\gamma}(s-t)_\alpha+
 g_{\gamma\alpha}(t-r)_\beta .
\]
相对颜色相位由 \(-i f^{abc}T^a T^b=A T^c/2\) 固定。对自能记 \(u=\ell,v=K-\ell,X=u-v,Y=v+K,Z=-K-u\)，两个外端的张量分别为
\[
\begin{aligned}
B_g&=\tfrac12[(D-2)XX+g(Y^2+Z^2)+YZ+ZY],\\
B_c&=(uv+vu)/2,\qquad
B_f=4(uv+vu-g\,u\cdot v).
\end{aligned}
\]
相邻两向量在这里是外积，鬼的两种路由取平均。\(B_g\) 的 \(1/2\) 来自玻色对称因子。

### 味投影

记 \(D_0,X_0,Y_0,H_0\) 是外腿分别按 \(1234,1432,3214,3412\) 排列的树，光子接头两个位置。对无标记的全对称 EEC 积分，圈端统一取 \(D_1\)，共轭端为
\[
  n_f D_0-X_0-Y_0+N_\gamma H_0,\qquad N_\gamma=\frac{(\sum_i e_i)^2}{\sum_i e_i^2}.
\]
异味按 \(i<j\) 求和，同味的四个树带 \((+,-,-,+)\) 和 \(1/(2!2!)\)。按积分变量重命名合并同配线的项，再把不同配线的卷积保留为两项，即得此式。单独固定某个探测对的有标记分布需先还原相应置换。上一轮 [五体开线味计数](abrr.md) 用同一规则。

对 \(D_0\) 和 \(X_0,Y_0\) 的树色内积除以 \(N_c\) 分别为 \(F/2\) 和 \(F(F-A/2)\)。两条胶子连接开线时，相对于以上内积，parallel 的两个比值为 \(2F-A,F-A\)，reverse 的两个比值为 \(2F-A/2,F-A/2\)。例如
\[
\frac{1}{N_c}\sum_{abc}{\rm tr}(T^aT^bT^c)^2
= \frac{F}{2}(F-A/2)-\frac{F}{4N_c}=F(F-A/2).
\]
这里平方为两个相同色迹的乘积。对于 \(H_0\)，在各条费米子线上作电荷共轭平均。只有跨线双胶子图的完全对称色迹保留，两个顺序分别乘 \(1/16\)，外部权重为
\(\kappa=N_\gamma d^{abc}d^{abc}/N_c\)。相应的 S 是已有 [单态四夸克实虚](singlet_rv.md) 的另一路计算，整合时只取一次。

### 归一与接口

[核文件](../results/v4q_kernel.json.gz) 包含 27 图、174 个图与树干涉，合并同色、同外分母和同圈分母后为 329 行、171006 个非零单项式。每行依次记录颜色、外树分母掩码、圈分母掩码、系数表。掩码 \(i\) 表示四个低位选出的动量和 \(P_i\)，重复掩码保留幂次。外分母是 \(P_i^2\)，圈分母是 \((\ell+P_i)^2\)。每个单项首两项为有理数的分子与分母，随后为
\[
 D,\quad s_{12},s_{13},s_{14},s_{23},s_{24},s_{34},\quad
 \ell^2,2\ell p_1,2\ell p_2,2\ell p_3,2\ell p_4
\]
的指数。labels 给出构成该行的图、树配线及树的光子位置，routing 给出原圈动量在新基 \((p_1,p_2,p_3,p_4,\ell)\) 上的系数。

除去颜色及电荷 Born 和后，数值权重为 \(2/32\)，分子 2 来自实部干涉，分母 32 为固定自旋 Born 的 4 与 \(a^3 d\Pi_4\) 转换的 8。用于外相空间时裸圈还要乘
\[
 e^{3\gamma_E\epsilon}
 \frac{\Gamma(1-\epsilon)^2}{(1-\epsilon)\Gamma(2-2\epsilon)^2}.
\]
本文另报的圈 Laurent 系数只含这一式中的 \(e^{\gamma_E\epsilon}\) 和取实部。未包含四体耦合反项 \(-\beta_0 B_4/\epsilon\)。相同树、测度约定见 [四体树](v4b.md)。

### 独立检查

[逐图检查](../src/v4q_check.py) 以两种外部动量配置和 \(D=4,6\) 的显式 Clifford 矩阵算出 636 个分项，整数相点上误差为零。\(N_c=2,3,4,5\) 的生成元直接缩并误差最大 \(8.89\times10^{-15}\)。16 组树端 Ward 恒等式逐多项式成立。另有 [独立双切](v4test.md)。

对 \(\ell,\ell+P\) 两传播子，局部紫外残数按
\(1\mapsto1,\ \ell^\mu\mapsto-P^\mu/2,\ \ell^\mu\ell^\nu\mapsto P^\mu P^\nu/3-g^{\mu\nu}P^2/12\) 取出。三传播子仅二次项 \(\ell^\mu\ell^\nu\mapsto g^{\mu\nu}/4\)。这里各图的秩使更多传播子均无紫外极点。以树自旋因子为单位，顶角纠正为 \(1\)，夸克自能为 \(-1\)，三胶子顶角为 \(3\)，胶子、鬼、夸克泡各为 \(19/12,1/12,-4/3\)。逐干涉式精确验证 174 条，求和得 \(\beta_0+2F\)。这个局部紫外投影不包含外腿无尺度积分的紫外与红外拆分。

## 二、两个末态通用的全维一圈积分

[约化器](../src/v4q_ibp.py) 同时接收上面的核与 [双胶子表](../results/v4g_kernel.json.gz)。设一组有序圈掩码 \(M=(m_0,\ldots,m_{n-1})\)，动量 \(P_i=P_{m_i}\)。定义
\[
\begin{aligned}
 \mathcal F&=\sum_{i<j}x_i x_j(P_i-P_j)^2,\\
 M_{n,k}[u]&=(-1)^n\Gamma(n-D/2-k)
 \int_{x_i\ge0}\delta(1-\sum_i x_i)\prod_i dx_i\,
 u(x)(-\mathcal F-i0)^{D/2+k-n}.
\end{aligned}
\]
\(k\) 为升维次数，每次加二。先用 \(d_a=(\ell+P_a)^2\) 将 \(\ell^2\) 写作 \(d_a-P_a^2-2\ell P_a\)，消去一条分母或下降分子次数。剩余线性因子 \(2\ell p_i\) 要么以 \(-2\sum_j x_jP_j p_i\) 代换，要么两两 Wick 配对，每对给 \(-s_{ij}\) 且 \(k\mapsto k+1\)。单点、无尺度的子图置零。

取 \(x_0=1-\sum_{i>0}x_i\)，并先在分子中消尽 \(x_0\)。记
\[
 q_i=(P_i-P_0)^2,\quad G_{ij}=q_i+q_j-(P_i-P_j)^2,\quad
 b=G^{-1}q,\quad \tau=q^T b,\qquad i,j>0.
\]
记 \(F_j[u]\) 为在 \(x_j=0\) 面上的 \(M_{n-1,k}[u]\)。对 \(u(-\mathcal F-i0)^{D/2+k-n+1}\) 沿 \(x_i\) 分部积分，得到
\[
 M_{n,k}[x_j u]=b_j M_{n,k}[u]
 +\sum_{i>0}(G^{-1})_{ji}
 \big(F_0[u]-F_i[u]+M_{n,k+1}[\partial_i u]\big).
\]
再取 \(u=x_i\) 并求和，利用 \(\sum x_i\partial_i\mathcal F=2\mathcal F-\sum q_ix_i\)，得到标量维移式
\[
 (D+2k-n+1)M_{n,k+1}[1]
 = \sum_{i>0}q_i M_{n,k}[x_i]-F_0[1].
\]
以上等式先在边界项可积的维数推导，随后亚纯延拓。系数只在非退化 Gram 和一般质量下直接计算。特殊面要在组合后取极限，程序没有在零 Gram 上直接除法的数值处方。

令 \(B(s)=M_{2,0}[1]\)，则
\[
 M_{3,0}(0,s,t)=\frac{1-2\epsilon}{\epsilon(s-t)}[B(s)-B(t)],\qquad B(0)=0 .
\]
对盒、五边形，在第二个等式用第一个消去 \(M_{n,0}[x_i]\)，解出 \(M_{n,0}[1]\)，留下 \(M_{n,1}[1]\)。对更高维的标量反向求解降维。最后保留四类基。主积分表 [四夸克](../results/v4q_ibp_q.json.gz)、[双胶子](../results/v4q_ibp_g.json.gz) 中键的格式如下。

|键|积分|
|---|---|
|\((0,i)\)|不变量掩码 \(i\) 的原维泡|
|\((0,i,j,k)\)|三条边的不变量掩码给出的原维三质量三角|
|\((1,m_0,\ldots,m_3)\)|路由 \(M\) 的 \(D+2\) 维盒|
|\((1,m_0,\ldots,m_4)\)|路由 \(M\) 的 \(D+2\) 维五边形|

每个键后为分子、分母的整数数组，按 \(\epsilon\) 升幂。基保留不同路由，未强求最小数量。任意新一般有理相点可直接调用 Reduction(S).reduce(load('q_kernel')) 或使用 g_kernel。这里 S 为六个 python-flint 有理数，次序同上，和为一。

[独立高维检验](../src/v4q_high.py) 在 \(D=10,12\) 分别除去公共的 \(\Gamma(\epsilon)\) 和时间样相位，将正幂 \(\mathcal F^{D/2+k-n}\) 直接展开。分子用热核 \(\exp(t\partial_\ell^2/4)\) 的 Taylor 系数求各阶收缩，每一项通过
\(\int_\Delta x^a=\prod a_i!/(n-1+\sum a_i)!\) 积分，无 Gram 求逆。两个文件中 2392 种不同的路由与分子组合在一组一般有理外不变量上各验两次，[4784 个有理数等式](../results/v4q_high.json) 全部成立。这些高维检验在去掉公共极点后进行，不用于从离散维数拟合四维极点。

## 三、双极点、单极点和有限项

在裸圈结果上乘 \(e^{\gamma_E\epsilon}\) 取实部。固定有理相点时只有泡的系数及泡函数能产生极点。泡的展开为
\[
 e^{\gamma_E\epsilon}{\rm Re} B(s)
 =\epsilon^{-1}+2-L
 +\epsilon(4-2L+L^2/2-7\pi^2/12)+O(\epsilon^2),\qquad L=\ln s.
\]
[检验程序](../src/v4q_poles.py) 另一端用一圈红外算符和独立的树色相关算出
\[
  -\frac{\sum_i C_i}{\epsilon^2} B_4(D)
  +\frac{1}{\epsilon}\left[
       (\beta_0-\sum_i\gamma_i) B_4(4)
       -2\sum_{i<j}\ln s_{ij}\,B_{ij}(4)\right],
 \quad \gamma_q=\tfrac32 F,\quad \gamma_g=\beta_0/2.
\]
\(B_{ij}\) 为在树内积中插入 \({\bf T}_i\cdot{\bf T}_j\) 的结果。双极点乘的 \(B_4(D)\) 必须展开至线性。对四夸克，直接项的 \(12,13,14\) 色相关比值依次为 \(A/2-F,2F-A,A/2-2F\)，交换项依次为 \(A/2-F,F-A,A/2-F\)。\(34,24,23\) 的比值同前。对双胶子，将两个树色序记为 \(T^aT^b,T^bT^a\)。\(13\) 插入将其分别送到 \(-A T^aT^b/2,\delta^{ab}{\bf1}/4\)，\(12\) 插入为 \((A/2-F)\) 倍原序减去 \(\delta^{ab}{\bf1}/4\)，\(34\) 插入比 \(12\) 多 \(F-A\) 倍原序。树自旋的纵向部分按 [四体树](v4b.md) 恢复鬼修正。

三个物理相点分别为 \((2,2,10,2,8,10)/34,\ (8,5,6,4,9,7)/39,\ (31,17,23,13,19,11)/114\)。逐色比较所有 \(\epsilon^{-2},\epsilon^{-1}\) 常数和每个独立 \(\ln s_I/\epsilon\) 系数，两个末态均精确通过。四体未分辨积分还会新增极点，这项检验没有覆盖它们。

### 升维盒和有限项

[有限项程序](../src/v4q_finite.py) 使用 Bern、Dixon、Kosower [hep-ph/9708239](https://arxiv.org/abs/hep-ph/9708239) 附录 I、II 的标量函数，具体复用 [已有实现](../src/singlet_box.py)。本测度的三质量三角为其 \(-I_3^{3m}\)。依次将盒角质量平方排成 \(0,u,v,w\)，其中 \(uv=0,\ w>0\)，两条对角线为 \(s,t\)。则
\[
 M_{4,1}(4)=\frac{2\tau}{st-uw}
 \begin{cases}
 Ls_{-1}^{2me}(s,t;u,w), &v=0,\\
 Ls_{-1}^{2mh}(s,t;v,w), &u=0,\ v>0.
 \end{cases}
\]
前式的 \(u=0\) 为单质量盒。\(M_{5,1}\) 在四维附近有限，且这里每个约化系数都在 \(\epsilon=0\) 消失，仅在求固定外动量的常数项时可删。全维约化表保留它们。

独立积分将 \(x_0,x_1\) 与 \(x_2,x_3\) 两两分组，写成 \(\lambda(y,1-y),(1-\lambda)(x,1-x)\)。先积 \(y,\lambda\)，记 \(a=sx+w(1-x), b=ux+t(1-x), c=vx(1-x)\)，有
\[
 M_{4,1}(4)=-\int_0^1 dx\,
 \frac{g(a,c)-g(b,c)}{a-b},\qquad
 g(a,c)=\frac{a\ln(a/c)}{a-c}.
\]
\(c=0\) 时分子按 \(\ln(a/b)\) 处理。第二个相点的 13 个四夸克盒和 51 个双胶子盒在 55 位十进制工作精度下与解析式的最大 \(|\Delta|/(1+|I|)\) 为 \(9.26\times10^{-56}\) 以下。数值精度比较没有给出严格截断误差界。

对 S 另把两条流所在的线交换并平均，扣除 \(D\) 维树极点的线性项，和 [MCFM 螺旋度](singlet_rv.md) 的四维 \(\mathcal V_4\) 比较。三点最大缩放差低于 \(4.7\times10^{-16}\)。[有限项数据](../results/v4q_finite.json) 的 finite 为统一流代表下原始 CDR 值，singlet 子项才是转换后对照。该对照只涉及 S。以上 Laurent 展开固定四个已分辨外动量，不能直接逐项积分至软、共线端面。

## 四、高阶 \(\epsilon\) 项及交叉检验

[高阶程序](../src/v4q_eps.py) 同时使用以上两个主积分表以及 [双胶子单态盒](v4test.md) 的同格式约化。在上述三个相点给出全部四夸克、双胶子色系数的 \(\epsilon^{-2}\) 至 \(\epsilon^2\) 数值，圈测度和相位与第三节一致。[高阶结果](../results/v4q_eps.json) 中 q 表示四夸克，g 表示双胶子非单态，s 表示双胶子单态。按不同测量对使用这些核时依然要完成外部置换。

### 有限基的可积扇区

对三质量三角、升维盒、升维五边形分别取 \(\alpha=1,1,2\)，\(\beta=n-2\alpha\)。把正质量 \(s_{ij}\) 对应的边记为图边。取最大的单纯形坐标为主坐标，除以此坐标后得到 \(y_h=1\)，其他 \(0\le y_i\le1\)，记 \(U=\sum_i y_i\)，则
\[
 e^{\gamma_E\epsilon}\operatorname{Re}M_{n,k}
 =(-1)^k e^{\gamma_E\epsilon}\cos(\pi\epsilon)\Gamma(\alpha+\epsilon)
 \sum_h\int_{[0,1]^{n-1}}d^{n-1}y\,
 U^{-\beta+2\epsilon}\Big(\sum_{i<j}s_{ij}y_i y_j\Big)^{-\alpha-\epsilon}.
\]
这里 \(s_{ij}=(P_i-P_j)^2\)，指标指圈传播子。

在 \(h\) 的邻点取 \(y_r\) 最大，将其他邻点按 \(y_r\) 缩放。由于本题的图至多有两个非邻点，除一个可能的 \(y_u y_v\) 项外，全体单项式均有公因子 \(y_r\)。若该项存在，分为 \(y_u\le y_r,\ y_u y_v\le y_r\le y_u,\ y_r\le y_u y_v\) 三域。分别作 \(y_u=y_r t_u\)，或 \(y_r=y_u t_r,y_v=t_r t_v\)，或 \(y_r=y_u y_v t_r\)。所得子域仍是单位方体，单项变换在对数坐标上的行列式绝对值为一。

若单项映射矩阵为 \(E\)，\(\sum_{i<j}s_{ij}y_i y_j=t^b V(t)\)，则
\[
 \int d^{n-1}t\ t^{a-b\epsilon}\,
 V^{-\alpha}U^{-\beta}\exp[\epsilon(2\ln U-\ln V)],
 \qquad a_j=\sum_i E_{ij}-1-\alpha b_j .
\]
程序逐域检查 \(U,V\) 均有正的常数项且 \(a_j\ge0\)。因此在固定非退化外不变量下可以对 \(\epsilon\) 逐项展开。外动量趋近奇异面时 \(V\) 的下界可以趋零，不能据此推导整个 EEC 逐项可积。

### 对数求积与直接非整维检验

逐维另作 \(t=c x/[1-(1-c)x]\)。将 \(\ln(t/x)\) 留在光滑函数中，\(x^a\ln^j x\) 用投影至前 \(N\) 个移位 Legendre 多项式的插值权重。用
\[
 L_m(a)=\int_0^1x^a P_m(2x-1)\,dx
 =\frac{\prod_{i=0}^{m-1}(a-i)}{\prod_{i=1}^{m+1}(a+i)}
\]
及其前两阶导数生成权重，整数 \(a\) 处直接作 Taylor 递推以避开虚假零分母。每个主积分保留三项，五边形首项外还乘 \(1+\epsilon\)。泡在 \(\epsilon^3\) 截断，由
\[
 e^{\gamma_E\epsilon}\cos(\pi\epsilon)\,
 \frac{\Gamma(1+\epsilon)\Gamma(1-\epsilon)^2}{\epsilon\Gamma(2-2\epsilon)}
 s^{-\epsilon}
\]
直接展开。这保证乘上可能带单极点的约化系数后仍保留至 \(\epsilon^2\)。

两次求积采用 \((N,c)=(25,0.31),(32,0.35)\)，交换 \(u,v\) 的顺序。第二个相点另取 \(\epsilon=\pm j/100,\ j=1,\ldots,5\)，逐点用 Gauss–Jacobi 权 \(x^{a-b\epsilon}\) 直接算非整维积分，再用未展开的主积分前因子与 IBP 系数重建各色结果，扣去已验证的两阶极点后作九次多项式插值。此项检验与主计算共用扇区，使用独立的求积权、Gamma 前因子和维数取值。差异指标均为 \(|\Delta|/(1+|v|)\)，仅用于判断数值稳定性。

每点有 3 个三质量三角、51 个盒、12 个五边形，共 66 个非泡基。三点的 12 个通道中，两组网格在 \(\epsilon^1,\epsilon^2\) 上最大差异分别为 \(1.03\times10^{-13},1.32\times10^{-13}\)，常数项与第三节解析计算的最大差异为 \(4.07\times10^{-15}\)。第二个相点的非整维方法对 66 个主积分三项的最大差异为 \(2.18\times10^{-11}\)，对 12 个通道常数、一次、二次的最大差异分别为 \(2.31\times10^{-12},4.70\times10^{-13},4.72\times10^{-10}\)。数值表保留双精度数据供复算，不将全部末位解释为可信精度。

### 一个有严格余项界的交叉检验

[有理级数](../src/v4q_bound.py) 在第 2 点的三质量三角 \((8/39,7/39,1)\) 做了独立计算。设正权 \(w=(5,2,2)\)，单纯形坐标改为 \(x_i=w_i y_i/U,\ U=\sum_i w_i y_i\)，仍按每个主域的 \(y_h=1\) 处理。Jacobian 额外乘 \(\prod w_i\)。边系数乘 \(w_iw_j\)，沿同样的扇区提取公因子，得到新的 \(U,V\)。令 \(U_*,V_*\) 为各自最小与最大值的中点，正系数保证极值分别在全零、全一顶点。记
\[
 X=1-U/U_*,\quad Y=1-V/V_*,\quad T=U_*^2/V_*,\qquad
 \rho=\max(\|X\|_\infty,\|Y\|_\infty)<1.
\]
除去 \((\prod w_i) U_*^{-\beta}V_*^{-\alpha}T^\epsilon\)，引入辅助 \(\lambda\)，按总阶展开
\[
 (1-\lambda X)^{-\beta+2\epsilon}
 (1-\lambda Y)^{-\alpha-\epsilon}=\sum_{m\ge0}\lambda^m P_m.
\]
对 \(\lambda\) 微分可得
\[
 (m+1)P_{m+1}=
 \big[(m+\beta-2\epsilon)X+(m+\alpha+\epsilon)Y\big]P_m
 - (m+\alpha+\beta-1-\epsilon)XY P_{m-1}.
\]
以 \(P_0=1,P_{-1}=0\) 开始，\(H\) 为 \(X,Y\) 全体系数的公共分母。程序递推 \(m!H^m P_m\)，每步保留 \(\epsilon^0,\epsilon,\epsilon^2\)，在整数多项式环完成。最后逐单项乘 \(\prod_j (1+a_j+e_j-b_j\epsilon)^{-1}\) 积分，\(T^\epsilon\) 的对数用 180 位二进制 Arb 球计算。

三角的 \(\alpha=\beta=1\)。在复圆 \(|\epsilon|=1/4\) 上，每个指数对应的升阶乘除以 \(i!\) 至多 \(i+1\)。由卷积 \(|P_m|\le\binom{m+3}{3}\rho^m\)。利用比值递减和 Cauchy 界，扇区截至 \(N\) 后第 \(r\) 个 Taylor 系数的余项绝对值不超过
\[
 4^r\frac{\prod w_i}{U_*V_*}
 \max(T,T^{-1})\prod_j\frac1{1+a_j-b_j/4}
 \frac{\binom{N+4}{3}\rho^{N+1}}
 {1-\rho(N+5)/(N+2)} .
\]
本例 \(N=100,\ \max\rho=7/11\)。所有扇区界相加，剥离 \(e^{\gamma_E\epsilon}\cos(\pi\epsilon)\Gamma(1+\epsilon)\) 的三角结果见 [误差表](../results/v4q_bound.json)。下表绝对界另含十进制显示舍入。

|幂|系数|绝对误差上界|
|---|---:|---:|
|0|6.436419392878247|\(1.79\times10^{-13}\)|
|1|18.59886978835914|\(7.18\times10^{-13}\)|
|2|30.04371624668066|\(2.86\times10^{-12}\)|

高阶表中此三角的数值均落在对应的截断界内。这里只对这一组三角系数给出严格数值界，其余主积分和最终色系数的网格变化仍是数值诊断。

## 复算

在工程根目录运行，环境按 README 配置。双胶子核与四体树源码须在同一工程。

~~~sh
export PYTHONPATH="build/lib:src"
export OPENBLAS_NUM_THREADS=1
python src/v4q_kernel.py
python src/v4q_check.py
python src/v4q_poles.py
python src/v4q_high.py
python src/v4q_finite.py
python src/v4test_box.py
python src/v4q_eps.py
python src/v4q_bound.py
python tests/v4q_test.py
~~~

