# 五体双实的单味和投影与初级线辐射

沿用[总约定](conventions.md)，\(D=4-2\epsilon,\ Q=1,\ f=T_Fn_f,\ s_{ij}=2p_i\cdot p_j\)。这里从独立 Dirac 振幅切分 \(q_1\bar q_2 Q_3\bar Q_4 g_5\) 末态中与 \(f\) 成正比的非 singlet 部分。对称测量后，在除去耦合、颜色及初态迹因子之前，两个所求运动学自旋和为
\[
 \boxed{\mathcal R_{C_F^2 f}=|P|^2+|S|^2,\qquad
 \mathcal R_{C_F C_A f}=|W|^2-\tfrac14(|P|^2+|S|^2).}
\]
\(P\) 和 \(S\) 分别为初级及次级线上发射一个光子型胶子的规范不变振幅。下文给出 \(P\) 全体探测器的 CDR 积分、PP 与 PG 的反冲角极点减除及三阶最高极点。次级发射及其虚修正在[次级谱函数](abvp.md)单独处理。初级虚图与对应有限余项见[四体虚图](abrr_virt.md)。以下带调节或技术切的裸积分不能直接计入物理四维 \(C(z)\)。

## 1. 开线振幅

用 \(K=p_3+p_4,\ k=p_5,\ L=K+k,\ s=K^2,\ l=L^2\)。定义
\[
 D(r)=\frac{\gamma\cdot r}{r^2},\quad H=\gamma\cdot e_\gamma,\quad V=\gamma\cdot e_g,\quad
 j^\mu=\bar u_3\gamma^\mu v_4,\quad
 J^\mu=\bar u_1[\gamma^\mu D(p_1+L)H+HD(-p_2-L)\gamma^\mu]v_2.
\]
若 \(F,G\) 所对应的出射动量为 \(a,b\)，则初级线上的三种电磁顶点位置给出
\[
 R(F,a,G,b)=\bar u_1\left[
 FD(p_1+a)GD(p_1+L)H
 +FD(p_1+a)HD(-p_2-b)G
 +HD(-p_2-L)FD(-p_2-b)G\right]v_2.
\]
写下所有十一张图，取三胶子顶点的动量为 \(k,-L,K\) 全出射。
\[
\begin{aligned}
 P_L&=R(V,k,\gamma^\mu,K)j_\mu/s,&
 P_R&=R(\gamma^\mu,K,V,k)j_\mu/s,\\
 S_L&=J_\mu\bar u_3VD(p_3+k)\gamma^\mu v_4/l,&
 S_R&=J_\mu\bar u_3\gamma^\mu D(-p_4-k)Vv_4/l,\\
 T&=\big[(J\cdot j)(-L-K)\cdot e_g+(j\cdot e_g)J\cdot(K-k)
 +(J\cdot e_g)j\cdot(k+L)\big]/(sl).
\end{aligned}
\]
令 \(P=P_L+P_R,\ S=S_L+S_R,\ W=(P_L-P_R-S_L+S_R)/2+T\)。将 \(e_g\) 替换为 \(k\)，连续传播子相消，四条有序振幅分别变为 \(J\cdot j\) 乘 \(1/s,-1/s,1/l,-1/l\)。由 \(L\cdot J=K\cdot j=0\)，三胶子项变为 \((1/l-1/s)J\cdot j\)。故三种组合的 Ward 恒等式分别成立。电磁顶点的 Ward 消去在同一色序的插入点之和内完成。程序 [abrr_tree.py](../src/abrr_tree.py) 使用显式四分量 Dirac 自旋基，光子三种空间极化和胶子两种实横向极化。

## 2. 色迹、味数与测量置换

对固定实胶子色标 \(a\)，对 \(b\) 求和，取
\[
 c_P=\tfrac12\{T^a,T^b\}\otimes T^b,\quad
 c_S=T^b\otimes\tfrac12\{T^a,T^b\},\quad
 c_-=[T^a,T^b]\otimes T^b=-T^b\otimes[T^a,T^b].
\]
全振幅为 \(c_PP+c_SS+c_-W\)。由 \(T_F=1/2,\ \sum_b T^b X T^b=(\mathrm{tr}(X)\mathbf1-X/N_c)/2\)，对所有颜色求和并除以 \(N_c C_F T_F\) 得
\[
 G=\begin{pmatrix}
 C_F-C_A/4&2C_F-3C_A/4&0\\
 2C_F-3C_A/4&C_F-C_A/4&0\\
 0&0&C_A
 \end{pmatrix}.
\]
例如非对角元来自 \(\sum_{abc} d^{abc}d^{abc}\)，为 \((N_c^2-4)/(4N_c)\)。与交换子的交叉项含完全对称和反对称张量的乘积，恒为零。

在任意有序相点上令 \(X=\operatorname{Re}\sum P S^*\)，则页首的两式右端还分别有 \(4X,-3X/2\)。把次级费米子线倒向，\(P\) 只有一个矢量顶点，而 \(S\) 的两个顶点对换顺序。由电荷共轭恒等式，求和后 \(X(3,4)=-X(4,3)\)。初级线的三个和两个顶点也给相同奇性。对这两个交换任一个，\(|P|^2,|S|^2,|W|^2\) 均为偶。开区间无标记 EEC 的各组权重均保留对应交换对称性，因而可以先投影掉 \(X\)。单独的 \(13\) 对不满足此条件，逐点删掉有序的 \(X\) 会得到错误结果。

|探测器组|无序对，每对带 \(x_i x_j/2\)|
|---|---|
|PP|12|
|PG|15、25|
|SS|34|
|PS|13、14、23、24|
|GS|35、45|

记 \(\kappa=(\sum e_i)^2/\sum e_i^2\)。异味取 \(i<j\)，按 \(e_i M_i+e_j M_j\) 展开。对称积分后每个固定电磁味有 \(n_f-1\) 个直接平方，电荷干涉若定义为一次实部则带 \(\kappa-1\)。同味时有两种配线，每种配线有电磁流置于任一条线的两种位置。相对交换一条反夸克线的配线带负号，整体相空间为 \(1/(2!2!)\)。同一配线的平方及两种流位置的相互干涉补回前两种系数各自缺少的 \(+1\)。配线不同的交换干涉只有一个连续的费米子闭合轨迹，只带 \(\sum e_i^2\)，无独立的 \(n_f\)。故页首两式包括同味直接项。不同流位置的干涉另属 \(\kappa\) 项，不能用此处的 Furry 奇性一并删除。五体 \(q\bar q ggg\) 树图无额外味和。四体同味交换乘虚泡等项则依然可能给 \(f\)，不能由五体计数排除。

取 [EERAD3 固定版本](https://gitlab.com/eerad-team/releases/-/tree/36ebb48299a6f8299d7eb9ccdc3a9b4ac7d1efe9) 的 src/Zqq/treeZQ.f 第 11834、12626、13531、13725 行和 sigZQ.f 第 805–836 行。令 \(\mathrm{tt1}\) 为 \(A14352+A15432\) 在 \(1\leftrightarrow2,3\leftrightarrow4\) 四种置换上的均值，\(\mathrm{tt3}=B12354+B15234\)。在该程序的矩阵元约定下
\[
 |P|^2=8B15234,\quad |S|^2=8B12354,\quad
 |W|^2=4(\mathrm{tt1}-\mathrm{tt3}/2).
\]
其 \(f\) 部分为 \(C_F f (N_c\,\mathrm{tt1}-\mathrm{tt3}/N_c)/2\)。用 \(1/N_c=C_A-2C_F\) 改写后，两种系数分别为 \(\mathrm{tt3}\) 和 \((\mathrm{tt1}-\mathrm{tt3})/2\)，即页首自旋和除以 8。这个因子仅用于比较 EERAD 的被积矩阵元。

## 3. CDR 迹与初级发射的测量角

用 \(\mathrm{tr}\,\mathbf1=4\)，定义 \(R^\alpha=R(V,k,\gamma^\alpha,K)+R(\gamma^\alpha,K,V,k)\)，\(H^{\alpha\beta}=\sum R^\alpha R^{\beta *}\)。电流及胶子取 \(-g\) 收缩。令 \(p_{3,4}=(K\pm\sqrt s\,n)/2,\ K\cdot n=0,\ n^2=-1\)，有
\[
 \sum j^\alpha j^{\beta *}=2s(-g^{\alpha\beta}+K^\alpha K^\beta/s-n^\alpha n^\beta),\qquad
 |P|^2=\frac2s(g-H(nn)),\quad g=-g_{\alpha\beta}H^{\alpha\beta}.
\]
[abrr_wick.py](../src/abrr_wick.py) 对六张图的 21 个独立图对逐一展开 12 个伽马矩阵的迹。将首矩阵与第 \(j\) 个矩阵配对带 \((-1)^j\)，每个闭合 Lorentz 收缩给 \(D\)，每个迹的单位项乘 4。保留
\(H(nn)=c+\sum_{i\le j}h_{ij}(p_i\cdot n)(p_j\cdot n)\)，\(i,j=1,2,5\)。
[整数系数表](../results/abrr_tensor.json) 给出 3749 个非零单项及全部索引定义。设 \(K\) 静止系内 \(\mathbf n\) 为单位向量，写 \(H(nn)=c+\mathbf n^T M\mathbf n\)。Ward 恒等式给 \(g=(D-1)c+\operatorname{tr} M\)。只有三个外部空间向量，因此 \(M\) 的非平凡子块至多三维，额外方向的单位项 \(c\) 仍按 \(D-1\) 计数。

记 \(E=K^0,\ \mathbf U=\mathbf K/E,\ \beta=|\mathbf U|,\ \delta=s/E^2,\ d=D-2\)。带星号者取 \(K\) 静止系，方向定义用与实验室平行的坐标轴。以下用归一化球面测度，
\[
 f_D(r)=\frac{(1-r^2)^{(D-4)/2}}{B(1/2,(D-2)/2)},\qquad
 x_{3,4}=E(1\pm\mathbf U\cdot\mathbf n).
\]
* 对 PP、PG，角平均给 \(2g(D-2)/[s(D-1)]\)。外部的测量仍需另乘。
* 对 SS，有 \(z_{34}=\delta/[1-(\mathbf U\cdot\mathbf n)^2]\)。只有 \(z>\delta\) 有贡献，两根的绝对值 \(r=\sqrt{1-\delta/z}/\beta\)。记 \(m=\hat{\mathbf U}^T M\hat{\mathbf U}\)，投影为
\[
 \frac2s\frac{s}{2z}\frac{f_D(r)\delta}{\beta^2r z^2}
 \left[g-c-r^2m-\frac{1-r^2}{d}(\operatorname{tr}M-m)\right].
\]
* 对任意 \(i=1,2,5\) 与一个次级粒子，令 \(h=p_i\cdot K/(x_i E)\)，\(\hat a=\mathbf p_i^*/p_i^{*0}\)。
\[
 z_{i3}=h\frac{1-\hat a\cdot\mathbf n}{1+\mathbf U\cdot\mathbf n},\quad
 R\hat e=h\hat a+z\mathbf U,\quad R^2=(h-z)^2+\delta z(1-z),\quad r=(h-z)/R .
\]
合并 \(i3,i4\) 后得到
\[
 \frac{2x_i E f_D(r)}{sR}\left\langle
 (1+\mathbf U\cdot\mathbf n)^2(g-c-\mathbf n^T M\mathbf n)
 \right\rangle_{\hat e\cdot\mathbf n=r}.
\]
平方中的一个因子来自能量，另一个来自测量 delta 的 Jacobian。置 \(\mathbf n=r\hat e+\sqrt{1-r^2}\,\mathbf m,\ \Pi=1-\hat e\hat e^T\)。奇矩为零，二阶矩为 \(\Pi_{ij}/d\)，四阶矩为 \((\Pi_{ij}\Pi_{kl}+\Pi_{ik}\Pi_{jl}+\Pi_{il}\Pi_{jk})/[d(d+2)]\)。[abrr_angles.py](../src/abrr_angles.py) 据此解析消去全部次级方向。

## 4. 五体相空间

\(D\) 维两体总相空间是 \(\Phi_2(s)=s^{-\epsilon}(4\pi)^\epsilon\Gamma(1-\epsilon)/[8\pi\Gamma(2-2\epsilon)]\)。单条质量为零的相空间为 \(\Phi_2(1)x_i^{D-3}dx_i d\hat\Omega_i/(2\pi)\)。积分次级两体，除以 Born 的 \(\Phi_2(1)\) 和迹 \(2(D-2)\)，乘 \((8\pi^2 e^{\gamma_E\epsilon}/(4\pi)^\epsilon)^3\) 后，初级辐射裸系数为
\[
 \mathcal N_D\int_{K^0>0,\,s>0}s^{-\epsilon}
 \prod_{i=1,2,5}x_i^{D-3}dx_i\,d\hat\Omega_i\,
 \big\langle|P|^2\,{\cal M}(z)\big\rangle_{\mathbf n},\qquad
 \mathcal N_D=\frac{1}{32(1-\epsilon)}
 \left[\frac{e^{\gamma_E\epsilon}\Gamma(1-\epsilon)}{\Gamma(2-2\epsilon)}\right]^3.
\]
已除去 \(a^3 C_F^2 f\)。外部三腿置换为 \(a,b,c\)，定义
\[
 u=z_{ab},\quad v=z_{ac},\quad
 w=z_{bc}=u+v-2uv-2\sqrt{u(1-u)v(1-v)}\cos(\pi\phi).
\]
\(u,v\) 各带 \(b_D(u)=[u(1-u)]^{-\epsilon}/B(1-\epsilon,1-\epsilon)\)，\(\phi\) 带 \(\pi\sin^{D-4}(\pi\phi)/B(1/2,(D-3)/2)\)。取 \(t,r,u,v,\phi,\lambda\in(0,1)\)，
\[
 x_a=t,\quad x_b=r\frac{1-t}{1-tu},\quad
 m=(q-p_a-p_b)^2=(1-t)(1-r),\quad
 x_c=\frac{\lambda m}{1-tv-x_b w},\quad s=m(1-\lambda).
\]
能量 Jacobian 为 \((x_b/r)(x_c/\lambda)\)，逐个减去未来光锥内剩余总动量允许的最大能量，故 \(K^0>0\)。PP 固定 \(u=z\)，取 \(a,b,c=1,2,5\)，PG 改为 \(1,5,2\) 并乘 2。SS 的可测条件令 \(\mu=1-\lambda\)，有 \(E=E_0+H\mu,\ H=x_c/(2\lambda)\)，需 \(z(E_0+H\mu)^2-m\mu>0\)。将两实根分隔的左右有效区间与 \([0,1]\) 取交，用到根距离的平方根作变量。

## 5. 数值复算与局限

[检查记录](../results/abrr_checks.json) 用 SU(2) 至 SU(5) 生成元直接收缩色迹，最大绝对差 \(6.67\times10^{-16}\)。8 个独立五体相点中光子与胶子的 Ward 范数比小于 \(1.62\times10^{-16}\)，置换奇偶性误差小于 \(6.67\times10^{-16}\)。EERAD3 与显式自旋和最大相对差 \(1.07\times10^{-14}\)。量纲迹在 \(D=4,6\) 的独立 Clifford 计算最大相对差 \(1.23\times10^{-14}\)，六维另取沿额外空间方向的非零投影。非整数 \(D=4.381\) 的迹恒等式误差小于 \(2.72\times10^{-15}\)。两点的 SS、PS、GS 子角平均与直接 8 点方位求和相对差小于 \(1.39\times10^{-14}\)。缩放 \(k\to10^{-7}k\) 后，\(P,S\) 分别除以相应质点对的软核 \(2p_i\cdot p_j/(p_i\cdot k\,p_j\cdot k)\) 乘四体树振幅平方，偏离 1 小于 \(8.1\times10^{-8}\)。

[D=6 裸积分](../results/abrr_primary_D6.json)及[D=4 技术切](../results/abrr_primary_D4.json)均用 8 个随机化 Sobol 序列，每序列 \(2^{12}\) 点，列顺序 PP、PG、SS、PS、GS、总和。每个角度复用相同 8 个种子，角点间相关。表中误差是序列均值的样本标准差除以 \(\sqrt8\)，不能保证覆盖稀有奇异区域。\(z=1/2\) 时前者为 \((7.626\pm0.139)10^{-6}\)，后者为 \(47.03\pm0.98\)。技术切只用于排查测量实现，要求 \(s_{34},s_{15},s_{25}>0.01\)，未去切外推。PP 与 PG 的进一步降维和分区最高极点见[反冲角积分](abrr_recoil.md)。

从项目根目录顺序执行

~~~bash
export OPENBLAS_NUM_THREADS=1
python src/abrr_wick.py
python src/abrr_checks.py
python src/abrr_angles.py
python src/abrr_angles.py 4
python src/abrr_recoil.py
python src/abrr_strip.py
python src/abrr_euler.py
python src/abrr_leading.py
python src/abrr_virt_check.py
python tests/test_abrr.py -v
~~~

完整对照需 gfortran，亦可通过 FC 指定编译器。纯 Python 单元测试读取已保存的四体对照表，五体直接对已验证散列的 EERAD3 代数式求值。复算与匹配的不同精度含义见各专题页。
