# 四粒子簇中三条与四条负幂角边的全阶计算

本页补足[四粒子簇](v20rfour.md)的最后一类支撑。对一般 \(N\)，先给出有限的解析计算规则，再说明 \(N=1\) 采用了哪些加速及交叉核验。全篇用 \(b=-\epsilon\) 和 K 单位。开角谱的双实分支是 \(z^{N-1+3b}K_N/16\)，本页只占其中一部分。

令四腿能量为 \(x,y,r,s\)，和为 \(\Sigma\)。记
\[
 E=D_{02},\quad U=D_{03},\quad R=D_{12},\quad F=D_{13},\quad Z=D_{23},
 \qquad T=xrE+xsU+rsZ,\qquad W=T+xy+yrR+ysF .
\]
把分子中所有负幂边的**下标**集记为 p，从 0 开始。\(I,J\) 分别列内部质量与外部分数和的掩码，可重复。\(I\) 的 13、15 分别表示 T、W。W 至少出现一次。本页只处理 \(p=034,124,0123\)。前三条边中一种排列先交换 2、3 使其统一成 \(EFZ\) 分母。外能量掩码同时交换。

## 1　任意阶为何只需有限个图形

[证书](../results/v20rfcycleall.json)从原始 j 层筛出 13 种支撑共 5,331 行。每条角分母都是一次极。按 [Lagrange 反演](v20rfour.md)做任何高阶移位，只会使原有角幂增加。删去角边就回到[不含回路的路径](v20rfglobal.md)，无需把正幂分子变成新的独立分母。下文先在原支撑不消边的部分上讨论。令
\[
 e=\sum_{i=0}^3 X_i+5-2|I|-|J|.
\]
去掉共同能量尺度后，总和幂为 \(\Sigma^{-5-8b-e}\)。

在初始 Schwinger 图中固定 W 的参数为 1。对每种原支撑，[生成器](../src/v20rfcycleall.py)核对全部零斜率本原射线。它们只有单个其它参数趋零，或全部其它参数同时趋于无穷。第一类面对角边的一次极或整数质量极给正的参数幂，W 自身使高斯非退化。第二类改定其它参数之一为 1，就是 W 的参数趋零。仅保留角分母的图仍连通四腿，测量相对向量也有严格正的精度，故这个面有 W 的正参数幂。任意角分子都是高斯矩，不能在这些面上产生新的行列式零点。因此泛型 b 下可在整支撑撤去 W 的附加 \(\rho\)。对拆开的有理项，必要时按[多参数取常数](v20rfglobal.md)保留共同移位。

外和相乘时，写 \(S_{12}=r+s,\ S_{13}=x+r+s\)。保留 \(EFZ\) 要求 \(S_{12}\) 至多出现一次，因为每增加一次该分母要乘 \(rsZ\)。对 \(m\ge1\) 用
\[
 \frac{1}{S_{12}S_{13}^m}=\frac{x^{-m}}{S_{12}}-
                         \sum_{k=1}^m\frac{x^{k-m-1}}{S_{13}^k}.
\]
同理 \(J=5,10\) 的重数不会增长，因为 \(Q_5=xrE,\ Q_{10}=ysF\)。若出现它们，记相应分数和为 L，令 \(\sigma=1,-1\) 对应 5、10。对 L 中两能量同时取 Euler 导数得到
\[
 (A+4b)\langle1\rangle=(5+8b+e)\langle L/\Sigma\rangle+
 \sigma\bigg\langle\sum_{M\in I}
 \frac{xr E-\mathbf1_{M=15}ys F}{Q_M}\bigg\rangle,
 \qquad A=5+\sum_{i\in L}X_i-|I|-1 .
\]
原始 \(A\in\{1,2,3\}\)，未删边的 Taylor 移位不能使它减小。这一消元的第一项把外和 L 换成总和，第二项总会删掉一条边。实现见 [v20rfeuler](../src/v20rfeuler.py)。结果只需 \(J\) 为空，或只含掩码 3、12、13 中的一种。含 T 时只会为空或只含 13。

## 2　四条角边

在 \(EURF\) 的分母上，用
\[
 rsZ=W-xy-xrE-xsU-yrR-ysF
\]
递归消去分子 Z。消去一条角分母的项交给[叶图和三边图](v20rffin.md)。一旦 W 的全部负幂消失，角部分就是两个无质量泡。每个泡对只含多项式的分子，可令同一横向向量的两条平方边均为零，因为约掉分母后是无尺度积分。于是 \(p_i^2=0,\ p_i\cdot p_1=1/2\)，正交分量的平方为 \(-1/4\)。旋转不变性给出
\[
  \langle Z^m\rangle=(-1/2)^m\sum_{a=0}^{\lfloor m/2\rfloor}
  {m\choose 2a}\frac{(1/2)_a}{(1/2+b)_a}.
\]
特别地 \(m=2\) 时等于 \([1+1/(1+2b)]/4\)。能量平均是 Dirichlet 矩，若有 \(x+r\) 的分母，先合并 x、r 再积。

其余项可以统一求出。模四条角边，令 \(Z=(W-xy)/(rs)\)。再对两测量腿和两未测腿分别做两种排列的平均。[多项式整除检验](../src/v20rfcycleall.py)中的 rectangle_symbols 对 12 个原始系数逐个通分。乘 \((rs)^2\)，剥去颜色比 \(1,-3/2,1/2\) 后只剩
\[
 \begin{array}{c|c|c}
 j & (I,J)& [W^{-1}]\\ \hline
 3 & ((15),(5)) & \Sigma (b^2-1)\\
 3 & ((15,15),()) & \Sigma (3+4b-b^2/2-b^3+b^4/2)
 \end{array}
\]
所有 \(W^{-2}\) 和 \(j=2\) 的系数为零。这里实质上用了四次排列平均，单条源一般不为零。投影到四条角边后 \(B_0=y,\ B_1=x\)，含 \(Q_5\) 的修正已删边。反演中的总质量正幂不再有贡献，因它只能乘已经为零的 \(W^{-2}\) 系数。故第 N 阶只需将剩余标量乘
\[
 M_N=\sum_{i+j=N}{N+1+3b\choose i}{N+1+3b\choose j}
               (x/\Sigma)^i(y/\Sigma)^j .
\]
[七轴原算法](../src/v20jfull_box.py)可直接乘这份多项式。[另一种六矩递推](v20rfbox6.md)用 Mellin 卷积将七维积分化为一个 Gauss 函数乘积的一维矩，算到 N 阶只用 \(O(N^2)\) 次有理级数操作。两个算法在 N 为 0 至 3 的全部极点和有限项上相等。

## 3　三条角边，先减去相邻边

对 \(EFZ\) 分母，记 \(m=\deg_R,\ l=\deg_U\)。用恒等式
\[
 R^m U^l=(R-E)^m(U-F)^l+
 \sum_{\substack{0\le a\le m,\ 0\le c\le l\\a+c>0}}
 (-1)^{a+c+1}{m\choose a}{l\choose c} E^a F^c R^{m-a}U^{l-c}.
\]
和式的每个项都删掉了 E 或 F，[lower](../src/v20jfull_linear.py)送给两边树或单边。第一项避免对分数变量求高阶导数。

含 T 的图用[三腿缩放和四边形](v20cycle.md)，不含 T 用[双侧转移](v20jfull.md)。两图中，取测量相对向量 \(D=p_0-p_1\)，剩余测量精度为 \(X,Y\)，满足 \(X+Y=1\)。记
\[
 p_0=\xi+YD,\qquad p_1=\xi-XD,\qquad
 \binom{r p_2}{\sigma p_3}
 =\begin{pmatrix}A_0&A_1\\B_0&B_1\end{pmatrix}
 \binom{p_0}{p_1}+\binom{\eta_2}{\eta_3}.
\]
\(\sigma\) 是变量替换后的第三腿尺度，程序中为 S.z，此处与第 1 节的符号无关。每个分量上，\(\xi\) 是方差 \(1/2\) 的独立噪声。两项 \(\eta\) 的协方差矩阵为 \(\frac12\left(\begin{smallmatrix}a&d\\d&c\end{smallmatrix}\right)\)。例如含 T 的图中
\[
 (A_0,A_1,B_0,B_1)=(k+\ell p,\ell q,p,q),\qquad
 (a,d,c)=(w+\ell^2 v,\ell v,v).
\]
记 \(f=r-A_0-A_1,\ g=\sigma-B_0-B_1\)。给定 D 时，线性量 \(r(R-E),\sigma(U-F)\) 的均值为 \(|D|^2(\mu,\nu)\)，协方差为 \(2|D|^2 C\)，其中
\[
 \mu=A_0-A_1-(Y-X)f,\qquad \nu=B_1-B_0+(Y-X)g,\qquad
 C=\begin{pmatrix}a+f^2&-d-fg\\-d-fg&c+g^2\end{pmatrix}.
\]

设 \(n=|I|\)，\(\Delta\) 是测量相对向量精度。取 \(u,v,q\) 对同类、异类配对，记 \(i=m-2u-q,\ j=l-2v-q,\ k=u+v+q\)。保留 \(i,j\ge0\) 的三元组。Wick 定理与测量径向 Gamma 给出的因子为
\[
 \sum_{u,v,q}
 \frac{m!\,l!\,\mu^i\nu^j C_{11}^u C_{22}^v(2C_{12})^q}{i!\,j!\,u!\,v!\,q!}
 \Delta^{k-1-n+2b}\Gamma(1+n-k-2b).
 \tag{1}
\]
剩余能量幂为 \(r^{X_2+2-m}\sigma^{X_3+2-l}\) 乘各图的分数因子和雅可比。[显式算法](../src/v20rfcyclelinear.py)中的 parameters、pairings、moment 与 chain 实现 (1)。代码把 Gamma 统一除以 \(\Gamma(1-2b)/[b(1+2b)]\)，在最终归一时乘回。即使 \(k\ge n+1\) 也可用 Gamma 递推，不能丢掉过零因子。

原始 13 个支撑中，三边行都有 \(X_2+2\ge m,\ X_3+2\ge l\)。Lagrange 移位每产生一个 R 必同时带 r，产生一个 U 必同时带 s。第 1 节对嵌套分数和做部分分式时只改变 x 的幂。故这两个不等式在任意 N 均成立，(1) 不会引入新的非单项分母。对[证书的八种图](../results/v20rfcycleall.json)逐轴执行线性消元，除外和 3 和 12 的两图外，全部非零切向根只有单位尺度。这两个例外的末根还含 \(-1/2\)，[同步缩放和碰撞留数](v20rfperiods.md)给出完整两区的普通多重 ζ 值归约。

## 4　零斜率面和 N 为 1 的计算

用式 (1) 时，两种图的径向量 V 趋零给 \(C=O(V)\) 和 \(\Delta=O(1/V)\)，后一个量的首系数为正。雅可比给 \(V^{-2}\)，连同非整数幂后净尺度至少是 \(V^{n-1}dV\)。所以这一面并没有需要补加的接触。其它单独的非绝对收敛项照第 1 节保留共同移位。六或七个轴的推前每轴至多一极，径向 Gamma 至多一极，故三边项到常数的保守权界是七或八。这里未把删边产生的低拓扑权界强行降低。

大表计算时另用了一种算法，见[径向导数](../src/v20rfring.py)。它沿用 [三腿缩放](v20cycle.md) 和[全质量](v20jfull.md)的条件角矩，先以能量分部积分去掉 \(p_i^2\)。要把总和幂从 \(-5-8b\) 改为 \(-5-8b-e\)，再对它求导。这样会生成单个高至 \(V^{-3}\) 的表面项。以原始 Schwinger 参数给出的共同调节
\[
 (V f_*)^\delta
 =\left(\frac{y\lambda_{23}}{\lambda_{02}\lambda_{13}}\right)^\delta
\]
替代单纯的 \(V^\delta\)。两者的有限部差是 \(\int [V^{-1}]\mathcal I\,\log f_*\)。对每个 \(V^{-j}\) 单项取其余因子的 \(j-1\) 次系数，保留有理幂中的 b。程序对每组都检查不乘 \(\log f_*\) 的总留数为零。另有两种交叉检验。

1. [第二种缩放](../src/v20rfst.py)把 T 的参数留在双侧转移图中。第 191 组 FFF 主核有 48,329 项，面有 54,821 项。[两图结果](../results/v20rfst_check.json)从最高极点到有限项完全相同。
2. [相邻边减法核验](../tests/v20rfcyclelinear_check.py)从原始输入重算 [191 组 FFF](../results/v20rfcyclelinear_191-0.json) 和 [215 组单态](../results/v20rfcyclelinear_215-6.json)。在 (1) 中分别得到 1,428 和 611 个幂向量。直接加回树项后，两组与径向导数法的差均为零。

当外和为 \(S_{12}\) 时，面 \(V=0\) 还可以在分区前先积掉两个变量。相对于 \(t^{-1}\) 这一基准，把 \(t^i(1+t)^j\) 的积分写成
\[
 B_{ij}(C,D)=\frac{(Cb)_{i+1}(Db)_{-1-i-j}}{((C+D)b)_{-j}} .
\]
这来自 \(t^{Cb}(1+t)^{-(C+D)b}\) 加权的两个 Beta 积分的商，负位移也按 Gamma 比定义。两个变量分别取 \((C,D)=(1+u,1+u),(1-u,2+u)\)。令 \(u^2=0\) 就可同时积掉 1 和 \(b\log f_*\)。要保留基准 Beta 函数本身的导数。[实现](../src/v20rfjoint.py)把它留在二分量的联络中。[214 组](../results/v20rfjoint_214_0.json)同拆开两区的传统算法相等。[210](../results/v20rfjoint_210_0.json) 与[213](../results/v20rfjoint_213_0.json) 的共同面均只在第 0 区记一次。

## 5　计数与复算

在 \(N=1\) 的[逐输入台账](../results/v20rfour_coverage.json)中，本页共有 18,678 行。四边的 1,059 行使用第一色与有理比例，剩余 17,619 行中每个物理输入只归到一组。第 164、172 组先对称再合并，第 200 组同时含有三边与四边。Euler 分部积分删边后的树项在[总表生成器](../src/v20rfcycle_join.py)中单独加回一次。程序直接按分子矩阵行化简求各组的颜色关系，检查每个独立色的区域、面项与完整计数。[结果表](../results/v20rfcycle_answer.json)列出逐色 K 和各来源的 SHA-256。

在工程根目录设置 Python 路径、单线程环境和本机编译器。直接核对已有结果可运行

~~~powershell
python src/v20rfcycle_build.py
python src/v20rfcycle_join.py
python tests/v20rfbox6_check.py
python tests/v20rfperiods_check.py
~~~

重建需在独立工作副本中进行。若缺少本节的积分结果，以下命令从输入重新计算，已保存的分组会被沿用。原生整数传输在本机采用 MinGW 与 build/lib 内的 python-flint DLL。主程序按组启动独立进程。第 194 组的进程内存上限为 1510 MiB。

~~~powershell
python src/v20rthree_compile.py
python src/v20rfcycleall.py
python src/v20rfcycle_build.py --resume
python tests/v20rftransfer_check.py
python tests/v20rfcyclelinear_check.py
python tests/v20rfst_check.py
~~~
