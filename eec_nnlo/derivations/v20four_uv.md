# 四体树 \(B_4\) 至 \(b^1\) 的有限 GPL 解

沿用 Born 归一、CDR、\(a_s=\alpha_s/(2\pi)\)、\(b=-\epsilon\) 和 \(0<z<1\)。本节给出开角四体实树
\[
 B_4=\left(G_F+E_0,\ G_A-E_0/2,\ D_q\right)
\]
的四列 \([b^{-2},b^{-1},b^0,b^1]\)。相应耦合反项为 \(\beta_0 B_4/b\)。若 RV 已经重整化，不能再加这项。这里的 \(B_4\) 不含 [六边插入 \(W\)](v20four.md)，后者有额外的非整数边幂。

**结果采用稀疏矩阵形式。** 只需 [有理系数与 748 个基函数](../results/v20four_k.json.gz)、下文式 (6) 的 \(43\times43\) 有理逆矩阵和式 (7) 的有限和。最高权为四，余下的 GPL 字母是十个一次或二次多项式的根。给定角度后没有未定边界常数，也没有待积的相空间变量。[求值器](../src/v20four_transport.py) 在矩阵上直接求 GPL 的局部级数。这里从物理反冲球面消去两个方向，未输入 NLO 谱或外部主积分的数值。相关的 [Spinning Energy Correlators at Next-to-Leading-Order in QCD](https://arxiv.org/pdf/2612.07378) 第 2–3 页介绍了另一种按图族构造 33 个主积分的办法。

## 1. 反冲方向和角 IBP

测量腿取 1、2，置
\[
 g=zxy,\quad A=x-g,\quad B=y-g,\quad m=1-x-y+g,\quad
 Z=gm/(AB).
\]
在 34 的静系，三、四腿方向相反。令 \(u=s_{13}=A(1-\hat p_1\cdot n)/2,\ v=s_{23}=B(1-\hat p_2\cdot n)/2\)，则 \(\hat p_1\cdot\hat p_2=1-2Z\)。六条边为 \((g,u,A-u,v,B-v,m)\)。所有内线在角变量中仅有三类非平凡方向，
\[
 u,A-u,\qquad v,B-v,\qquad H=g+u+v,\quad x+y-H.
\]
[四体树表](../data/v4b_tree.json) 的每个分子为三次式。按每个测量对重标号，保留 \(G_F,G_A,D_q,E_0\) 四列后再作颜色组合，[逐项相等性检查](../src/v20four_sphere.py) 覆盖 [全部 39 组](../results/v20_UV.jsonl.gz) 存档，包含 \(b^3\) 的迹项。相同方向先部分分式，不同方向有两条时用它们表示分子中的 u、v，若有第三条，用三条之间的非齐次仿射关系消去一条。单方向的横向二次矩为 \(1/(2+2b)\)，奇次为零。剩下的对象为
\[
 J_{pq}=\langle L^{-p}M^{-q}\rangle,\quad
 L=a+\ell\cdot n,\quad M=d+r\cdot n,\quad
 D=a^2-\ell^2,\quad E=d^2-r^2,\quad c=ad-\ell\cdot r.
\]
球面 \(S^{2+2b}\) 上积分 \(\operatorname{div}[\nabla L/(L^pM^q)]\)，从收敛维数延拓，记 \(\lambda=2+2b\)，得到
\[
 pD J_{p+1,q}+qc J_{p,q+1}
 =(2p+q-\lambda)aJ_{p,q}+(\lambda-p-q)J_{p-1,q}+qdJ_{p-1,q+1}. \tag{1}
\]
两个异向分母中至少一个是光样的，令 \(D=0\) 即可向下递推 q，再用互换式降低 p。单分母的光样矩为 \(bJ_{10}=(1+2b)/(2a)\)，\(bJ_{20}=b(1+2b)/(2a^2(b-1))\)。对类时分母有 \(E J_{02}=(2-\lambda)d J_{01}+\lambda-1\)。

[精确角约化](../src/v20four_reduction.py) 保留 b 为独立变量，得 [有理矩阵](../results/v20four_reduction.json.gz)
\[
 b\langle K_i\rangle=\sum_{j=0}^7 R_{ij}(x,y,g,b)\,\mathcal J_j,\qquad
 \mathcal J=(1,bJ_{uv},bJ_{u,B-v},bJ_{uH},bJ_{vH},bJ_{A-u,H},bJ_{B-v,H},bJ_H).
\]
下标表示一次分母。角核的共同测度为
\[
 \mathcal P(b)\,\frac{(xy)^2}2[z(1-z)(xy)^2m]^b\,dx\,dy,\qquad
 \mathcal P(b)=\frac{e^{-2\gamma_E b}}{(1+b)\Gamma(2+2b)}.
\]

## 2. 标量角函数

以光样 L 的零点作球极投影的无穷远点。立体坐标 \(p\in\mathbb R^{2+2b}\) 使 \(L=2a/(1+p^2)\)，令 \(w=c/a\)。对 M 配方为 \(w[(p-p_*)^2+E/w^2]/(1+p^2)\)，其中 \(p_*^2=2d/w-1-E/w^2\)。球面密度乘分母后余下 \((1+p^2)^{-2b}\)。用一个 Feynman 参数作卷积，得
\[
 J_{11}=\frac{1+2b}{c}\int_0^1 s^{2b-1}
 [s+(1-s)E/w^2+s(1-s)p_*^2]^{-b}\,ds. \tag{2}
\]
第二个分母也光样时，令 \(r_0=c/(2ad)\)，则 \(J_{11}=(1+2b)r_0^b\,{}_2F_1(b,b;1+b;1-r_0)/(bc)\)。两个 \(r_0\) 分别是 \(Z,1-Z\)。第二个分母类时时，括号为 \(E(1-\alpha_+s)(1-\alpha_-s)/w^2\)，其中 \(\alpha_\pm=1-w/(d\pm|r|)\)。因此所需内部展开为
\[
 bJ_{11}=\frac{1+2b}{c}
 \begin{cases}
 r_0^b[1+b^2\operatorname{Li}_2(1-r_0)],&E=0,\\
 (w^2/E)^b[\tfrac12+b^2(\operatorname{Li}_2(\alpha_+)+\operatorname{Li}_2(\alpha_-))],&E>0,
 \end{cases}
 \quad+O(b^3).
\]
类时单分母作一次极角 Beta 平均即可。下节的变量使 \(d+|r|=t,\ d-|r|=tq\)，
\[
 bJ_H=\frac{b}{t(1-q)}
 \left[\ln(1/q)+b\left(2\ln(1/q)-\operatorname{Li}_2(1-q)+\operatorname{Li}_2(1-1/q)\right)\right]+O(b^3).
\]
混合主积分还有 [独立递推检验](../results/v20master_check.json)。

## 3. 有理能量图与两种不同的径向幂

置
\[
 0<k,t<1,\quad X=(1-k)/(1-zk),\quad Y=k,\quad q=zXY,\quad
 x=tX,\quad y=tY,\qquad dx\,dy=\frac{t(1-q)}{1-zk}\,dt\,dk .
\]
于是 \(m=(1-t)(1-tq)\)，\((x+y)^2-4g=t^2(1-q)^2\)。混合主积分中的 w 只有 \(w_x=zy(1-y)/(1-zy),w_y=zx(1-x)/(1-zx)\) 和 \(x+y-w_x,x+y-w_y\) 四种。所有对数、二对数的有理自变量及其补量都可用 t 的一次因子表示。

令 \(F\) 为 \(\frac{t(1-q)}{1-zk}\frac{(xy)^2}{2}[z(1-z)(xy)^2m]^b \sum_j R_{ij}\mathcal J_j\)，四种物理分量保留，角核在 \(x,y\) 交换后取平均。设 \(s=1-t\)，则 \(sF=C s^b+S s^{2b}+o(1)\)，这里的 S 专指这一块的径向系数。第二种幂只来自 \(Z^b\) 分支。定义
\[
 \begin{gathered}
 A_0=X-q,\quad B_0=Y-q,\quad
 T(i,j,k)=h[2i+h(j^2+k^2)+2bjk]/(jk),\quad h=1+b,\\
 T_2=T(q,A_0,B_0),\quad T_{01}=T(A_0,q,B_0)+T(B_0,q,A_0),\\
 L=1+2b,\quad W=(XY)^2/[2(1-zk)],\quad
 U=z(1-z)(XY)^2(1-q),\\
 C=W U^b\Big((2L-2b+bh/2)T_{01},\
 (2L-2b+bh/(2+4h))T_2,\
 b(1-1/(1+2h))T_2,\ 0\Big),\\
 S=2W[z^2(XY)^2(1-q)^2]^b\,\Gamma(1+b)\Gamma(1-b)L
 (2T_2,T_{01}-T_2,0,0).
 \end{gathered} \tag{3}
\]
[代数证明](../tests/v20four_scalar.py) 对每个颜色取 \(m\to0\)，同向双光样项先提出 \(Z^b\) 和 Gauss 常数。其余三、四体质量的极点至多一次，\(v/B=u/A\)，故 \(H=g+(A+B)u/A\)。把每个混合主积分部分分式为 \(J_u,J_H\) 等，类时单分母的系数逐色消失。留下的有理式对任意 b 正好给式 (3)。[八个差分子](../results/v20four_scalar.json) 都为零。这一步保留到全阶，使径向极点所需的额外一次 b 幂有确定来源。

对 \(b^2 B_4/\mathcal P(b)\) 需要的密度为
\[
 \mathcal B(k)=
 C+S/2+b\,\mathrm{FP}\!\int_0^1F\,dt\pmod {b^4}. \tag{4}
\]
此处的 FP 逐系数取端点截断的常数项。两种 \(s^{ab-1}\) 的每个展开系数都是 \(\log^j(s)/s\)，其 FP 为零，两支精确积分正好给出前两项。先在固定 k 上的开区间成立。边界交换可用 [四体幂次证书](v20four.md) 或式 (1) 约化后分两图 \(s\lessgtr k\) 验证。具体地，最危险的残余分母 \(1-x\) 等价于 \(k+s\)，另端按交换处理。先固定内部 k 做角展开，在 \(s<k\) 图对 \(s/k\) 取端点差商。对 \(s>k\) 用 \(k/s\) 的正则性。测量腿软时两个能量幂抵消软流，余下各图至多带固定次对数。上述 FP 保留回冲与测量的完整变化。

## 4. 两层 GPL 的系数

取 \(G(a,w;t)'=G(w;t)/(t-a)\)，\(G(;t)=1\)。零点取通常的对数切向基，终点也取正则化常数。第一层关于 t 的九个字母为
\[
 0,\quad 1,\quad 1/X,\quad 1/Y,\quad 1/(zX),\quad 1/(zY),
 \quad 1/q,\quad (X+Y-zX)/q,\quad (X+Y-zY)/q .
\]
[部分分式生成器](../src/v20four_gpl.py) 先在两种方向分别代入角约化，乘回 Jacobian、测量和各主积分的有理前因子，通过精确因式分解验证字母覆盖。合计 [528 个有理项](../results/v20four_gpl.json.gz)。每项只需乘 \(1,\ln V,\ln^2V/2,\operatorname{Li}_2(U)\) 的线性组合。把 \(f(t)=f_0 t^d\prod_{a\ne0}(1-t/a)^{n_a}\) 代入对数，得到常数和权一 GPL。平方用 shuffle。二对数从 \(\operatorname{Li}_2(U(0))\) 出发，用 \(d\operatorname{Li}_2(U)=-\ln(1-U)\,d\ln U\) 给每个字母加前缀。对 \(1/(t-a)\) 直接再加前缀。对多项式或更高次极点，以有理原函数作分部积分，余项的 GPL 权少一。没有高于一次的终点极点。

[184 个不同的原函数块](../results/v20four_words.json.gz) 由 [代码](../src/v20four_words.py) 给出，共 6020 个乘积项。将 t 取 1，整理式 (4) 并加上式 (3) 的直接项。使用自然对数、实二对数以及正则化的 \(G(w;1)\)，所得 k 依赖向量记 \(\Phi\)。[最终压缩表](../results/v20four_k.json.gz) 可单独用于求值，不再需要前两张表。其非零数据为

- states 的 748 行是 \((\{\ell\},\{d\},w)\)。每行代表 \(\prod\ln\ell\,\prod\operatorname{Li}_2(d)\,G(w;1)\)。w 按 alphabet_t 从零开始编号。所有权至多三。
- weights 的四组依次为 \(G_F,G_A,D_q,E_0\)。每条 \([i,P,Q]\) 表示把 \(P\Phi_i/Q\) 加入该颜色。多项式按 \([[\nu_t,\nu_k,\nu_z,\nu_b],c]\) 的行表表示，系数为有理数，\(\nu_t=0\)，分母独立于 b。共有 2111 条有理系数。展开 b 的四个幂次，记 \(R\Phi=\mathcal B(k)\)，其中 R 为 16 行有理矩阵。
- matrix 第 i 行的条目 \([j,p,n]\) 表示 \(d\Phi_i\) 含 \(n\Phi_j\,d\log p\)。2988 条非零连接都降低一权。具体生成方法是乘积法则和
\[
 dG(a_1,\ldots,a_m;1)
 =\sum_{i=1}^m G(a_1,\ldots,\widehat a_i,\ldots,a_m;1)
 \,d\log\frac{a_{i-1}-a_i}{a_{i+1}-a_i},\qquad a_0=1,\ a_{m+1}=0 .
\]
恒等相同的相邻字母贡献按共同移动的极限合并，恒为零的差不贡献 \(d\log\)。该表用 [生成器](../src/v20four_k.py) 得到。常数 \(\operatorname{Li}_2(1)\) 为 \(\zeta_2\)，其微分为零。

## 5. 末层的显式有限和

令 \(p\) 遍历下列十项，行末数字依次为 \(L\) 中的指数 \(l_p\)。
\[
 \begin{array}{c|c}
 k,\ k-1,\ kz-1 &4,\ 4,\ 4\\
 k^2z-1,\ k^2z-2k+1,\ k^2z-2kz+1 &0,\ 0,\ 3\\
 k^2z-kz+z-1,\ k^2z-kz-k+z &0,\ 1\\
 k^2z^2-kz-k+1,\ k^2z^2-k^2z-kz+1 &1,\ 0
 \end{array}
\]
置 \(D=\prod p,\ L=\prod p^{l_p}\)，次数依次为 17、22。记 matrix 的对应整数矩阵为 \(A_p\)。则
\[
 \Phi'=\frac{H}{D}\Phi,\quad H=\sum_p A_p\,p'D/p,\qquad
 N=LDR,\quad B=DL'/L. \tag{5}
\]
D 的判别式为
\[
 -2^{18}(3z-4)^6(3z+1)^6(z^2-z-1)^8(z-2)^{12}(z+1)^{12}z^{84}(z-1)^{100}.
\]
在开区间每个根均为单根。各个有理分母中与 k 无关的多项式因子只有 \(z,1-z\)。

N 的 k 次数至多 42。从最高权到最低权依次求多项式矩阵 \(P,S\)，满足
\[
 N=DP'-BP+PH+LS,\qquad
 \deg P\le26,\quad [k^{22}]P=0,\quad\deg S<17 . \tag{6}
\]
逐列处理时 PH 已由更高权列决定。每一行的唯一解为下列 43 阶矩阵的逆乘 \([k^0,\ldots,k^{42}](N-PH)\)。其列是
\[
 jDk^{j-1}-Bk^j\quad(0\le j\le26,\ j\ne22),\qquad
 Lk^j\quad(0\le j<17)
\]
在同一单项基的系数。齐次解迫使有理导数 \((P/L)'=-S/D\) 只有单极且在无穷远消失。导数没有简单极点，故 \(S=0\)，\(P/L\) 为常数，删去的第 22 次系数使常数为零。这同时给出所有内角的可逆性。[有理求解器](../src/v20four_hermite.py) 对每个条目回代验证式 (6)。[中心角实例](../results/v20four_hermite.json.gz) 按每种颜色保存 \([i,j,P,S]\) 的非零行，i 是状态编号，j 是 b 次数，多项式从常数至高次。

选任意非奇异内点 \(k_*\)。记
\[
 \mathsf M_a=\frac1{D'(a)}
 \begin{pmatrix}H(a)&0\\S(a)&0\end{pmatrix},\quad
 U(k)=\left[I+
 \sum_{r=1}^{4}\sum_{D(a_1)=\ldots=D(a_r)=0}
 G(a_1-k_*,\ldots,a_r-k_*;k-k_*)\
 \mathsf M_{a_1}\cdots\mathsf M_{a_r}\right]
 \binom{\Phi(k_*)}{0_{16}}.
\]
每个矩阵乘积至多包含一次 S，且只能在最左侧，其余因子严格降权。因此五个矩阵的任意乘积都为零，所有乘积的 GPL 总权至多四。把下式的 16 列读为四组 b 多项式的系数，得到最终结果
\[
 \boxed{\quad
 (G_F,G_A,D_q,E_0)
   =\frac{\mathcal P(b)}{b^2}
      \left[\mathrm{FP}_{k=e}\,
       \begin{pmatrix}P(k)/L(k)&I_{16}\end{pmatrix}U(k)\right]_{e=0}^{e=1}
       +O(b^2).\quad} \tag{7}
\]
式 (6) 保证方括号内的原函数求导恰好为 \(R\Phi\)。式 (7) 是有限的 GPL 表达式。由于有理分式的中间极点，分开的单词统一从上半平面或下半平面绕过开区间内的实根。实际物理原函数在这些表观极点解析。各系数可沿同一路径到达两个端点。

式 (7) 中 FP 也只用有限阶。以 \(x=k\) 或 \(x=1-k\)，令 \(x\partial_x U=\sum_{j\ge0}M_j x^j U\)。\(U_{0,0}\) 由上式的正则化 GPL 常数项得到，以 \(U_{n,p}\) 表示 \(x^n\log^p x\) 的系数。取 \(U_{0,p}=M_0^p U_{0,0}/p!\)，对 \(1\le n\le4\) 降序计算 \(p=4,\ldots,0\)，
\[
 U_{n,p}=(nI-M_0)^{-1}
 \left[\sum_{j=1}^n M_j U_{n-j,p}-(p+1)U_{n,p+1}\right].
\]
L 在两端的零均恰为四次，所需常数项是 \(\sum_{n=0}^4[x^{-n}](P/L,I)\,U_{n,0}\)。括号整体有限，因而同时重标径向坐标时不会出现额外的尺度常数。

## 6. 可复核数值和运行方法

在 \(z=1/2\)，式 (7) 得到

|分量|\([b^1]\)|
|---|---:|
|\(G_F\)|−312.640123431484143194|
|\(G_A\)|−1035.699639206906955733|
|\(D_q\)|165.942362461139018288|
|\(E_0\)|−7.087266379599421626|
|\(B_{4,FF}\)|−319.727389811083564820|
|\(B_{4,FA}\)|−1032.156006017107244920|

[中心角 92 阶结果](../results/v20four_transport_92.json) 走下半平面，[56 阶结果](../results/v20four_transport_56.json) 走上半平面。两个系列都用 GPL 表，终点先求带对数的局部级数，再按式 (7) 取常数项。[另一条计算](../src/v20four_uv.py) 在式 (3) 后直接积两个能量变量，分开 \(s\) 和较小测量能量的两种次序，双指数求积到 [9 阶步长倒数](../results/v20four_uv_9_28_162_1.json)。这条路线共享角 IBP 和径向端点，独立检查其余的 GPL 变换。另一个独立输入为 v4b 的 NLO 匹配，仅覆盖 \(b^{-2},b^{-1},b^0\)。[内层检查](../results/v20four_anchor.json) 在 \(z=1/2,k=2/5\) 直接积分式 (4) 与全部 t 原函数比较，最大绝对差为 \(1.27\times10^{-20}\)。对 748 个函数的数值导数与 2988 项矩阵乘积比较，最大绝对差低于 \(1.20\times10^{-25}\)。

[九角结果和 UV 对照](../results/v20four_uv.json) 中 raw 按上表行序给出 \(b^{-2}\) 至 \(b^1\)。UV 依次为 FFF、FFA、FAA、FFf、FAf、Fff 的 \(b^{-3}\) 至 \(b^0\)。在中心角，两个轮廓的六行四列最大绝对差为 \(2.77\times10^{-19}\)，与独立两能量积分的最大差为 \(3.27\times10^{-11}\)。对 NLO 匹配的三行低阶结果，中心角最大绝对差为 \(2.55\times10^{-30}\)，九角的最大差除以 \(1+|\mathrm{ref}|\) 为 \(2.07\times10^{-10}\)，最差在 0.01。中心角 \([b^1](FF,FA,Ff)\) 减去翻转奇次符号后的旧 v4b 结果得到 \((-8.99\times10^{-5},-1.97\times10^{-3},8.25\times10^{-9})\)。减去 v20four 的四维求积结果得到 \((3.82\times10^{-5},-2.48\times10^{-5},1.42\times10^{-4})\)。这些差值可以在旧表末位区分两条数值路线。各角的局部级数阶数和比较值随行保留。原始 transport 文件中 Arb 的半径只计给定截断的浮点传播，不能当作级数尾的误差界。靠近端点时应单独检验结果的稳定性。

以 PowerShell 在 eec_nnlo 内运行。使用已有有理表求一个角度只需最后一组中的对应命令。参数顺序为截断阶、十进制工作精度、绕奇点的上下号、角度的分子和分母。后三项默认为 \(+1,1,2\)。每个角度都是独立计算，未对九角作插值。

~~~powershell
$env:PYTHONPATH="$PWD\build\lib;$PWD\src"
$env:OPENBLAS_NUM_THREADS=1

python src/v20four_reduction.py
python tests/v20four_scalar.py
python src/v20four_gpl.py
python src/v20four_words.py
python src/v20four_k.py
python src/v20four_hermite.py
python src/v20four_anchor.py
python src/v20four_uv.py 4 11 100 1
python src/v20four_uv.py 7 21 135 1
python src/v20four_uv.py 9 28 162 1

python src/v20four_transport.py 56 80 1
python src/v20four_transport.py 92 92 -1
python src/v20four_transport.py 54 82 1 1 4
python src/v20four_transport.py 54 82 -1 3 4
python src/v20four_transport.py 48 95 -1 1 100
python src/v20four_transport.py 48 95 1 1 20
python src/v20four_transport.py 48 95 -1 1 10
python src/v20four_transport.py 48 95 1 9 10
python src/v20four_transport.py 48 95 -1 19 20
python src/v20four_transport.py 48 95 1 99 100
python tests/v20four_gpl_check.py
~~~
