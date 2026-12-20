# Abelian 次级线修正的 SS 加权矩

采用项目 Born 归一，$a=\alpha_s/(2\pi)$，$\mu=Q$。仅考察额外胶子辐射在次级夸克线上及其虚修正，两个探测器都测量这个次级系统。剥去 $a^3 C_F^2 T_F n_f$，得到

$$
\boxed{\displaystyle
 \int_0^1 dz\,z(1-z) C_{SS}^{\rm sec}(z)
 =-\frac{4040959}{432000}-\frac{283\pi^2}{320}
  -\zeta_5+\frac{917\zeta_3}{2000}
  +\frac{\pi^2\zeta_3}5+\frac{18263\pi^4}{108000}
 =0.27653508489482926728388434471284\ldots .}
$$

这是对四、五部分子相空间直接做角矩的结果，不使用最终 $z$ 曲线。乘 6 才是 C 参数一阶矩中这部分的贡献。它没有包含其他测量对或同色的其他振幅。精确结果和中间积分分别在 results/abmom_exact.json、results/abmom_gpl.json。

## 1. 电流张量、测量和归一化

设次级系统动量 $k$，$Q=1$，$u=k^2$，仍用 [moments.md](moments.md) 的初级传播子 $A,B$，$K=A+B$，速度 $r=\sqrt{1-4u/K^2}$，$R=1-r^2$。次级割泡的标量系数为 $(2/3)a T_F n_f\,du/u$，源于积分过两体相空间的矢量流自旋和，见 [ibp_pp.md](ibp_pp.md) 第 3 节。次级流的相对修正剥去 $a C_F$，包括一次实辐射 $q_1\bar q_2 g_3$ 和两体曲面上的一次虚干涉。总响应相对 Born 为 $3/2$，d 维虚实极点和归一见 src/abvp.py。由于本权在 $z=0$ 消失，未切开的 gluon 线没有 SS 项。这里的 $3/2$ 只乘下面的两体测量，额外实辐射的测量差须另算。

在次级静止系记 $y_i=2E_i^*/\sqrt u$，$s_i=1-y_i$，$\boldsymbol n_i$ 是单位方向，$c_i$ 为它同 boost 方向的夹角余弦。$s_1,s_2>0,s_1+s_2<1$，$s_3=1-s_1-s_2$。以下用 $l$ 表示余下的一条腿。定义

$$
 w_l=\frac{1-\boldsymbol n_i\cdot\boldsymbol n_j}2=\frac{s_l}{y_i y_j},\quad
 x_i=\frac{K y_i}2(1+r c_i),\quad
 z_{ij}=\frac{R w_l}{(1+r c_i)(1+r c_j)}.
$$

因此权重事件和为 $u\sum_l s_l(1-z_{ij})/2$，$1/2$ 来自两个有序方向合并。两体 Born 将求和换成一个 $w=1$ 的反向配对。$du/u$ 被这个权中的 $u$ 抵消。$dA\,dB\,du$ 变换到 $K,r,\xi=(A-B)/(Kr)$ 后得到 $K^3 r^2\,dK\,dr\,d\xi/4$，$0<K<2/(1+r)$，$0<r<1$，$-1<\xi<1$。在归一的 $d\xi/2$ 平均下，外因子是 $(2/3)(1/2)(1/2)=1/6$。

令 $G_T(\boldsymbol n)=3(\mathbf1-\boldsymbol n\boldsymbol n^T)/2$。带方向的次级三体树相对于 Born 的张量为
$$
 \mathsf G_3=\frac{y_1^2G_T(\boldsymbol n_1)+y_2^2G_T(\boldsymbol n_2)}{s_1 s_2}.
$$
具体取 $u=1$ 验证无量纲衰变张量，定义
$$
 \Gamma^{\mu\lambda}=\gamma^\lambda\frac{\gamma\cdot(p_1+p_3)}{s_2}\gamma^\mu
 -\gamma^\mu\frac{\gamma\cdot(p_2+p_3)}{s_1}\gamma^\lambda.
$$
态和流守恒给时间行列为零。空间部分由 $-g_{\lambda\rho}\operatorname{tr}[(\gamma\cdot p_1)\Gamma^{a\lambda}(\gamma\cdot p_2)\bar\Gamma^{b\rho}]$ 得到 $4\sum_{i=1,2}y_i^2(\delta^{ab}-n_i^a n_i^b)/(s_1s_2)$。乘 $3/8$ 后有 $\operatorname{Tr}\mathsf G_3/3=(y_1^2+y_2^2)/(s_1s_2)$，与 $a C_F$ 归一的三体能谱一致。

### 一点评证与减除

在固定 $\boldsymbol n_i$ 下，对第二台探测器求 $w$ 矩。由 $\sum y_i=2$、$\sum y_i\boldsymbol n_i=0$，逐事例有 $\sum_j y_i y_j w_{ij}/4=y_i/4$，即一点评证 $y_i/2$ 的一半。投影在被测方向上的次级一点评证可以独立求出。因为
$y_i^2 y_j^2[1-(\boldsymbol n_i\cdot\boldsymbol n_j)^2]=4s_1s_2s_3$，纵向分量为
$$
 \sum_i\frac{y_i}2\boldsymbol n_i^T\mathsf G_3\boldsymbol n_i
 =3s_3\left(1/y_1+1/y_2+2/y_3\right).
$$
Dalitz 三角形上积分 $s_3/y_{1,2}$ 各为 $1/4$，$s_3/y_3$ 为 $1/2$。纵向系数为 $9/2$，虚图沿被测方向投影为零。完整修正的迹为 $3\cdot3/2=9/2$，横向系数故为零。这就得到一点评证 $(3/2)G_L$，$G_L=3\boldsymbol n\boldsymbol n^T$，以及次级二点的 $w$ 矩 $(3/4)G_L$。

本计算先积分整体衰变方向，可以采用另一种等价的实虚减除。把每个三体配置的测量改为其两体反向配对的均角结果，乘标量 $M=(y_1^2+y_2^2)/(s_1s_2)$。此项与两体虚图合并后为 $3/2$ 倍 Born 角矩。原三体权减去这个基准，软极限 $s_1,s_2\to0$ 或任一 $s_{1,2}\to0$ 时，能量有序和均合并为两体测量。张量在这些极限中也归并到同一两体轴。故均角后的差可直接取四维。特别地，这个处方仅在已对整体方向积分时成立，不能用 $G_T$ 替换固定方向的一点评证 $G_L$。保留下面的极化测量差对恢复正确端点至关重要。

## 2. 初级能量和次级球面平均

用 [nlo_ss.md](nlo_ss.md) 第 3 节对初级方向的有理矩。沿任意次级轴 $\boldsymbol n$ 收缩 $G_T$ 再积分 $K^3dK$ 和 $d\xi/2$ 得 $I(r)+P(r)(3c^2-1)$。若 $L=\ln[(1+r)/(1-r)]$，$a_r=r^2-1$，$t=(r^2-3)L+6r$，$u_r=(a_r^2+2)L+2r^3-6r$，则 $I,P$ 分别按
$\sum_{n=2}^6 I_n[2/(1+r)]^n/n$、$\sum_{n=2}^6 P_n[2/(1+r)]^n/n$ 求和，
$$
\begin{aligned}
 I_{2:6}&=(4L/r,-4L/r,2(1-a_r)L/r-4,a_r L/r,a_r^2 L/(4r)),\\
 P_{2:6}&=(-16t,16t,8u_r,-4a_r t,-a_r^2 t)/(32r^3).
\end{aligned}
$$

固定配对 $ij$，$w=w_l$。积分次级三体的整体转动，写 $d_i=1+r c_i$，则
$$
\begin{aligned}
 D&=\langle d_i^{-1}\rangle=\operatorname{atanh}(r)/r,\\
 K_w&=\langle (d_i d_j)^{-1}\rangle
 =\frac{\operatorname{asinh}(r\sqrt{w/R})}{r\sqrt{w(R+r^2w)}},\\
 H_w&=\langle c_i^2/(d_i d_j)\rangle
 =\frac{K_w-1+2(1-w)(1-D)}{r^2}.
\end{aligned}
$$
第二式先 Feynman 合并分母，再用 $\int_0^1 dt/[R+4r^2 w t(1-t)]$。第三式用 $r c_i=d_i-1$，且 $\langle c_i\mid c_j\rangle=(1-2w)c_j$。若张量取余下的方向 $l$，由动量守恒
$$
 y_l^2\langle (c_l^2-c_i^2)/(d_i d_j)\rangle=4s_l[H_w-(D-1)/r^2].
$$
所以只有 $l=1,2$ 需要这个额外项。两体 $K_1=D$，$H_1=(D-1)/r^2$，设
$$
 Z_0=R D,\qquad Z_2=R(3H_1-D).
$$
两体测量得 $B_* =\int_0^1dr\,r^2[I(1-Z_0)-P Z_2]/6$，与 [moments.md](moments.md) 第 8.1 节的 SS 结果一致，$B_* = 71/405+7\pi^2/108-3\zeta_3/5$。

## 3. 三体能量积分

把三体测量差改成 $w$ 的两个核，所有 $ds_1ds_2$ 积分均在上述三角形上，
$$
\begin{aligned}
 M_w&=\int ds_1ds_2\,M\sum_l s_l \delta(w-w_l)=2w A(w)/C_F,\\
 U_w&=\int ds_1ds_2\sum_{l=1,2}\frac{s_l^2}{s_1s_2}\delta(w-w_l)
 =2w\int_0^1\frac{t^2(1-t)dt}{(1-wt)^3}
 =\frac{w(6-5w)+2(1-w)(3-w)\ln(1-w)}{w^3(1-w)}.
\end{aligned}
$$
第一式即 [lo.md](lo.md) 的三体能量关联。第二式固定 $y_2=t$，再取 $y_3=(1-t)/(1-wt)$。两个核对应的有限组合如下，
$$
\begin{aligned}
 C_*={}&\frac32 B_*+\frac16\int_0^1dr\,r^2\int_0^1dw\,\Big\{
 I M_w(Z_0-RwK_w)\\
 &\quad+P M_w[Z_2-Rw(3H_w-K_w)]-12 P U_w Rw(H_w-H_1)\Big\}.
\end{aligned}
$$
$w\to1$ 的每个减项均与被减项在常数上相等，抵消 $(1-w)^{-1}$。$w\to0$ 时 $M_w\to3/2$，$U_w\sim w/6$。$r\to0$ 的表观 $r^{-2}$ 由 $D-1=O(r^2)$ 和 $K_w-1=O(r^2)$ 抵消。$r\to1$ 时 $I,P$ 至多长为对数。$K_w$ 的 Feynman 表示给 $0\le RwK_w\le1$，且 $\partial_w(RwK_w)$ 有界，故与 $w\to1$ 重叠的端点仍可积。src/abmom.py 直接计算此二重积分。

## 4. 有理化与精确闭式

令 $x=\sqrt{w/(R+r^2w)}$，则 $w=R x^2/(1-r^2x^2)$，$0<x<1$。写
$$
 \Delta=r[\operatorname{atanh}r-x\operatorname{atanh}(rx)],\qquad
 X_f(r)=\int_0^1dw\,f_w\Delta,\qquad f_j=\int_0^1dw\,w^j(1-w)f_w .
$$
其中 $f=M,U$，对应的常数为
$$
 (M_0,M_1,U_0,U_1)=
 (-11+4\pi^2/3,121/2-6\pi^2,7/2-\pi^2/3,-13+4\pi^2/3).
$$
利用 $r^2(D-wK_w)=\Delta$，三体有限部分即
$$
 C_*-\tfrac32 B_* =\int_0^1\frac{R\,dr}6\left\{
 I X_M+P\left[(3/r^2-1)X_M+12X_U/r^2
 -3\{M_0+2(1-D)M_1+4D U_0+8(1-D)U_1\}\right]\right\}.
$$
下标 $0,1$ 在此只指上述加权常数。$\ln(1-w)=\ln(1-x^2)-\ln(1-r^2 x^2)$。因此对 $x$ 积分用 $dx/(x-b)$ 的字母集合为 $0,\pm1,\pm1/r$。多重极点和多项式以 $(x-b)^{1-n}/(1-n)$ 分部积分，导数降低一个字长。各分项边界取先合并再截断的同一常数项。其递推在 src/abmom_exact.py 的 pole 和 coeff。

对 $G(a_1,\ldots,a_n;1)$ 取 $a_0=1,a_{n+1}=0$。由核的导数及分部积分得到
$$
 dG=\sum_{j=1}^nG(a_1,\ldots,\widehat a_j,\ldots,a_n;1)
 d\ln\frac{a_{j-1}-a_j}{a_{j+1}-a_j}.
$$
相同字母之间的项成对抵消，固定端点的正规化按 $x$ 的切向基点取值。只有 $\pm1/r$ 是动字母，所以剩余微分核仅为 $dr/r,dr/(r-1),dr/(r+1)$。当 $r\to0$，含任一动字母的字都有正幂抑制，其他是常数。这就固定了全部边界。函数 family 实现上式，$X_M,X_U$ 各得 11、7 个字。把 $I,P,D$ 乘入，shuffle 后有 27 个 GPL 系数。最后沿 $r$ 用 [moments_ggg.md](moments_ggg.md) 第 3 节相同的有理 IBP，在端点得到至多权 5 的交错 Euler 和，按 [moments_sia.md](moments_sia.md) 第 4 节消元，给出
$$
 C_*-\tfrac32B_*=-\frac{1384853}{144000}-\frac{2827\pi^2}{2880}
 -\zeta_5+\frac{2717\zeta_3}{2000}
 +\frac{\pi^2\zeta_3}5+\frac{18263\pi^4}{108000}.
$$
这是纯符号递推，未使用数值重构。

## 5. 复现和独立程度

~~~sh
python src/abmom.py
python src/abmom_exact.py
python tests/test_abmom.py
~~~

- results/abmom.json 使用 $[0,1]$ 的两半分别做幂次映射，再做 $N$ 点 Gauss–Legendre。$(N,p)$ 为 $(16,4),(32,5),(48,6),(72,7)$ 时同解析值的绝对差分别为 $5.46\times10^{-10},1.61\times10^{-14},1.25\times10^{-18},2.54\times10^{-23}$。这里比较的是同一球面核的两个积分路径。
- results/abmom_checks.json 的 trace_rel 在四个 Dalitz 点用显式 Dirac 矩阵验证 $G_3$，最大相对差 $1.52\times10^{-15}$ 以内。angle_abs 以 $82\times120$ 个角节点直接对三对测量与张量做求积，12 组点的最大绝对差 $7.65\times10^{-14}$ 以内。direct_dalitz_abs 在 $r=0.25,0.85$ 用原始 $s_i$ 并逐对相加，分别同 $M_w,U_w$ 约化结果相差 $4.53\times10^{-18},1.74\times10^{-14}$ 以内。这些是有限节点的观测差值。
- 次级衰变、初级张量、泡的归一化和包含虚图的 $3/2$ 为与其他方法共用的物理输入。这里在初级变量中直接积分一个双端消失矩，独立于把每个开放角度固定后再做投影的计算。

## 6. 两个较高矩的精确计算

设 $m_j=\int_0^1 z^j(1-z) C_{SS}^{\rm sec}(z)\,dz$。第 1 至 5 节求出了 $m_1$。沿同样的初级张量和次级实虚减除路径，得到

$$
\begin{aligned}
 m_2={}&\frac{22280863}{432000}-\frac{42469\pi^2}{25920}
       +\frac{11179\zeta_3}{18000}-\frac{37091\pi^4}{108000}
       +2\zeta_5-\frac{2\pi^2\zeta_3}{5}\\
    ={}&0.026235227498312634715824662249828\ldots ,\\
 m_3={}&-\frac{90169309}{1296000}+\frac{8212087\pi^2}{1944000}
       +\frac{242003\zeta_3}{54000}+\frac{62243\pi^4}{324000}
       -\frac{17\zeta_5}6+\frac{17\pi^2\zeta_3}{30}\\
    ={}&0.002331860891174627933564468313947\ldots .
\end{aligned}
$$

为简化张量处理，先计算 $T_n=\sum_{j=1}^n m_j$，逐事例的测量为 $u\sum_l s_l(1-z_{ij}^n)/2$。按第 2 节方式平均整体转动，记

$$
 Q_{ab}=\left\langle d_i^{-a}d_j^{-b}\right\rangle,\quad
 K^{[n]}=Q_{nn},\quad
 H^{[n]}=\frac{Q_{nn}-2Q_{n-1,n}+Q_{n-2,n}}{r^2},\quad
 D^{[n]}=\frac{Q_{n-1,n-1}-Q_{n-2,n}}{r^2}.
$$

这里 $n=2,3$，$H^{[n]},D^{[n]}$ 分别为 $c_i^2,(c_i c_j-c_i^2)$ 各乘 $(d_i d_j)^{-n}$ 的平均。由 $y_l c_l=-y_i c_i-y_j c_j$，

$$
 y_l^2\left\langle\frac{c_l^2-c_i^2}{(d_i d_j)^n}\right\rangle
 =4s_l H^{[n]}+2s_l D^{[n]}/w .
$$

所以可定义三个已包含角权的函数

$$
 (F_n,G_n,X_n)(w)=(Rw)^n
 \left(K^{[n]}, 3H^{[n]}-K^{[n]},12H^{[n]}+6D^{[n]}/w\right).
$$

$X_n(1)=0$。若 $B_j$ 是相同 $z^j(1-z)$ 权下的二体树矩，即 results/moments_secondary.json 中第 $j$ 条 SS 行第二个数除以 6，则

$$
 T_n=\frac{3}{2}\sum_{j=1}^n B_j
 +\int_0^1\frac{r^2dr}{6}\int_0^1dw\,\Big\{
 I M_w [F_n(1)-F_n(w)]+P M_w[G_n(1)-G_n(w)]-P U_w X_n(w)\Big\}.
$$

角度平均可以直接递推。$Q_{02}=1/R$。对 $1\le a\le b$ 记 $p=a+b$，$V=R+4r^2w t(1-t)$，用 Feynman 参数合并分母，余下极角积分为 $(1+\sqrt{1-V}\,c)^{-p}$ 在 $-1<c<1$ 的均值。这给出

$$
 Q_{ab}=\int_0^1\frac{dt\,t^{a-1}(1-t)^{b-1}}{\mathrm B(a,b)}
 \frac{\sum_{j=0}^{\lfloor (p-2)/2\rfloor}\binom{p-1}{2j+1}(1-V)^j}
 {(p-1)V^{p-1}}.
$$

$t\leftrightarrow1-t$ 对称后分子只含 $t(1-t)$。把它替换为 $(V-R)/(4r^2w)$，对 $L_m=\int_0^1 V^{-m}dt$ 递推

$$
 L_1=K_w,\qquad
 L_m=\frac{R^{1-m}+(2m-3)L_{m-1}}{2(m-1)(R+r^2w)}.
$$

上式来自对 $(2t-1)V^{1-m}$ 分部积分。$w\to0$ 时 $F_n,G_n$ 由 $0\le z_{ij}\le1$ 控制，$U_w=O(w)$ 抵消 $X_n$ 显式的 $1/w$。当 $w\ge 1/2$ 时，$V\ge 4r^2 wt(1-t)$，$w\partial_w V\le V$。对 $Q_{ab}$ 的 Feynman 被积函数求一次 $w$ 导数后，绝对值至多为原函数乘一个仅依赖 $a,b$ 的常数。对这里出现的 $a,b$，$(Rw)^n Q_{ab}\le 2^{2n-a-b}$，因为 $d_i,d_j\le2$。故 $r\ge1/2$ 时三个函数的导数一致有界。$r\le1/2$ 时可直接展开原始球面平均，或在上式中先取 $r=0$ 附近的偶幂展开，$1/r^2$ 的常数项消失。由此 $M,U$ 在 $w=1$ 的减除可以同 $r$ 积分兼容。

两个较高矩都只需第 4 节的字母表。src/abmom_higher.py 直接变换整个 $w$ 核，在同一 $x$ 截断下作端点正规化。各有 27 个 $r$ 方向的 GPL 系数，保存在 results/abmom_gpl_2.json 和 results/abmom_gpl_3.json。取 $T_n-T_{n-1}$ 得到 results/abmom_higher.json 的 $m_n$。

独立检查用 tests/test_abmom_higher.py 直接对每个 Dalitz 点、每个测量对取 $96\times144$ 方向节点。共 12 组点，$n=2,3$ 在标量及极化两通道的最大绝对差均小于 $6.86\times10^{-15}$。把 $Q_{ab}$ 手动写为 $L_m$ 的组合并积分原始 $(r,w)$ 两维核，各半区各 48 节点，$T_2,T_3$ 数值与解析值的差分别为 $1.24\times10^{-18},1.20\times10^{-18}$ 左右。

## 7. 用完整区间矩检验开放角度的 q 级数

src/abmom_series.py 只取 src/abss_series.py 的公开系数及点值，不调用第 4、6 节的积分。令

$$
 q=\frac{1-\sqrt{1-z}}{1+\sqrt{1-z}},\quad
 z=\frac{4q}{(1+q)^2},\quad
 C_N(z)=\frac1{3z^3}\sum_{n=2}^{N}q^n
 \big[c_n+b_n\ln(4q)+\tfrac12a_n\ln^2(4q)\big].
$$

这里 $C_N$ 是该次级修正的截断展开。积分 $z^j(1-z)$ 时，每项的 $dq$ 测度为

$$
 \frac{4^{j-2}}{3}\frac{q^{n+j-3}(1-q)^3}{(1+q)^{2j-1}}dq.
$$

两个端点均完整保留。即使 $j=1,n=2$，低端也只剩可积的对数。高端有三次零点。对有限 $N$ 作解析积分，定义 $J_{m,a,k}=\int_0^1 q^a\ln^k(4q)/(1+q)^m\,dq$。设 $\ell=\ln 4$，则

$$
\begin{aligned}
 J_{m,a,k}&=J_{m-1,a-1,k}-J_{m,a-1,k}\qquad(m,a\ge1),\\
 J_{m,0,k}&=\frac{2^{1-m}\ell^k+(m-2)J_{m-1,0,k}-kJ_{m-1,0,k-1}}{m-1}\qquad(m\ge2),\\
 J_{0,a,k}&=\left.(\ell+\partial_t)^k\frac1{a+1+t}\right|_{t=0},\\
 J_{1,0,0}&=\ell/2,\quad
 J_{1,0,1}=\ell^2/2-\zeta_2/2,\quad
 J_{1,0,2}=\ell^3/2-\ell\zeta_2+3\zeta_3/2.
\end{aligned}
$$

第二式用 $q/(1+q)^{m-1}$ 的导数。把 $(1-q)^3$ 展开为四项即可求和。递推采用 74 位浮点精度。另用 coeff(150) 返回的数组作 evaluate 点值积分，两个半区各 72 个节点时，三个矩与同截断阶下有限和的绝对差分别为 $7.74\times10^{-19}$、$2.33\times10^{-33}$、$2.38\times10^{-36}$ 以内。

### 逐项积分的收敛性

下述界只使用 src/abss_series.py 递推，证明得到的级数在这些矩下绝对收敛。它不涉及从轮廓积分到留数表示的证明。把三分量的 Jet 看作 $\mathbb C[s]/(s^3)$，取系数绝对值之和为范数。省略有限个起始项，$p_n=n+s$。代码 Sdata 中 $F_n$ 仅交错变号。设 $H_n$ 是同一函数中的 H 序列，与第 6 节的球面核无关。令 $U_n=p_n(H_{n+1}+H_n)$，则

$$
 U_n+U_{n-1}=\frac{2(2p_n-1)s}{p_n(p_n-1)}.
$$

右侧是 $O(n^{-1})$，相邻差为 $O(n^{-2})$。对交错和分部求和有 $U_n=O(1)$，再相加有 $\sum_{n\le M}U_n=O(\ln M)$。从 $H_{n+1}+H_n=U_n/p_n$ 得 $H_n=O(\ln n)$ 以及 $\sum_{n\le M}H_n=O(\ln M)$。

Sdata 的 J、K 序列分别满足下面的 $Y=F,H$ 递推，$\Delta X_n=X_n-X_{n-1}$，

$$
 p_n\Delta X_{n+1}=(p_n-1)\Delta X_n+2(2p_n-1)Y_n.
$$

因为
$\sum_{n=n_0}^M(2p_n-1)Y_n=p_M Y_M+(p_{n_0}-1)Y_{n_0}+
\sum_{n=n_0}^{M-1}p_n(Y_n+Y_{n+1})$，
故 J 序列有 $\Delta J_{n+1}=2F_n+O(1/n)$，K 序列有 $\Delta K_{n+1}=2H_n+O(\ln n/n)$。于是 $J_n=O(\ln n)$、$K_n=O(\ln^2 n)$。Sdata 的 $S_n=O(\ln^2 n)$、$B_n=O(n^2\ln^2 n)$。radial 中两个交错递推的非齐次项按 $n^{-2}$ 衰减，故径向 $I_n=O(n^{-1}),P_n=O(n^{-2})$，两者与 $S_n,B_n$ 对应收缩得到 $O(\ln^2 n)$。

coeff 中前因子的更新比为 $(n-1+s)/(n-3/2+s)$，所以乘积范数为 $O(\sqrt n)$。随后从 $q^n$ 到 $q^{n+2k}$ 的因子为
$(1/2)_k(p_n)_k/[k!(p_n+1/2)_k]$，
其范数一致为 $O((k+1)^{-1/2})$。这里两种 Pochhammer 比的对数导数都是相差 $1/2$ 的分母之差，累加时一致有界。对固定总阶 $d=n+2k$ 求和得到

$$
 |a_d|+|b_d|+|c_d|
 \ \le\ O\left(\sum_{n+2k=d}\sqrt n\,\ln^2 n\,(k+1)^{-1/2}\right)
 =O(d\ln^2 d).
$$

而 $\int_0^1 q^{d+j-3}(1-q)^3(1+\ln^2(4q))\,dq=O(d^{-4})$。因此可以交换级数与三个加权积分，截断积分尾部有宽松的 $O(\ln^2 N/N^2)$ 界。该渐近界没有指定常数，也不控制开放角度逐点的相对误差。

### 截断对照

下表记录有限和减去独立 GPL 闭式的实际差值。最后一列使用固定的二项式平均 $2^{-4}\sum_{k=0}^4\binom4k C_{N-k}$ 减弱截断奇偶交错，取三个矩的最大绝对差。此平均只用于附加对照，未改变点值函数。

| $N$ | $m_1$ 差 | $m_2$ 差 | $m_3$ 差 | 平均后最大差 |
|---:|---:|---:|---:|---:|
| 25 | $3.4640\,10^{-5}$ | $3.4370\,10^{-5}$ | $3.4104\,10^{-5}$ | $2.31\,10^{-7}$ |
| 50 | $-2.8382\,10^{-6}$ | $-2.8326\,10^{-6}$ | $-2.8269\,10^{-6}$ | $6.16\,10^{-9}$ |
| 75 | $6.3912\,10^{-7}$ | $6.3856\,10^{-7}$ | $6.3799\,10^{-7}$ | $7.84\,10^{-10}$ |
| 100 | $-2.1882\,10^{-7}$ | $-2.1871\,10^{-7}$ | $-2.1860\,10^{-7}$ | $1.82\,10^{-10}$ |
| 150 | $-4.7913\,10^{-8}$ | $-4.7903\,10^{-8}$ | $-4.7892\,10^{-8}$ | $2.36\,10^{-11}$ |
| 300 | $-3.4904\,10^{-9}$ | $-3.4902\,10^{-9}$ | $-3.4900\,10^{-9}$ | $7.23\,10^{-13}$ |

复现第 6、7 节须先完成第 5 节，另需 results/moments_secondary.json。完整数值见 results/abmom_higher_checks.json 和 results/abmom_series.json。

~~~sh
python src/abmom_higher.py
python src/abmom_series.py
python src/abmom_spectral.py
python tests/test_abmom_higher.py
~~~

## 8. 对 Legendre 函数留数逐项积分

另一个对照是对每个留数的完整 Legendre 函数积分。这个截断和第 7 节有限次多项式的截断有所不同。记 $x=2/z-1$，这里 $Q_{p-1}(x)$ 是第二类 Legendre 函数，$\lambda=p(p-1)$，定义

$$
 R_k(p)=\int_1^\infty dx\,\left(\frac{2}{1+x}\right)^k Q_{p-1}(x).
$$

取 $\mathrm{Re}\,p>1$。用自伴算子 $\mathcal D=\partial_x[(x^2-1)\partial_x]$ 及
$\mathcal D z^k=k(k-1)z^k-k^2z^{k+1}$，在 $x=1$ 处有
$(x^2-1)Q_{p-1}'\to -1$，无穷远处的边界为零。故

$$
 [\lambda-k(k-1)]R_k=1-k^2R_{k+1},\qquad R_0=1/\lambda .
$$

剩余种子是
$$
 R_1(p)=2\sum_{h\ge0}\frac{(-1)^h}{(p+h)^2}.
$$
证明可先取实 $p>2$。由 Legendre 三项递推，若 $F(p)=R_1(p)+R_1(p+1)$，则
$p F(p)+(p-1)F(p-1)=2/p+2/(p-1)$。又 $0\le R_1\le R_0$，因为 $Q_{p-1}(x)$ 在这里为正。故 $p F(p)-2/p$ 沿单位步长交错变号且趋零，只能恒为零。交错求和给出种子，解析延拓到 $\mathrm{Re}\,p>1$。$p=1+s$ 展开用 $R_1=\zeta_2-3s\zeta_3+21s^2\zeta_4/4+O(s^3)$，向前递推到所有 $n+s$。

src/abss_series.py 的 data 函数给出已乘 $s^3$ 的系数 $v_n(s)$。将
$2(2p-1)Q_{p-1}(x)/(3z^3)$ 乘 $z^j(1-z)$ 并积分，得到截断矩

$$
 m_j^{[N]}=\sum_{n=2}^N [s^2]\left\{
 v_n(s)\frac{2p-1}{3}\big[R_{j-1}(p)-R_j(p)\big]\right\},\qquad p=n+s.
$$

这里 $[s^2]$ 提取二次系数。第 7 节证明系数卷积界时，在求和前即对每项取了范数，故包括超几何展开在内的双重级数对这些积分绝对收敛，可以重新分组。下表的平均固定取 $2^{-8}\sum_{h=0}^8\binom8h m_j^{[N-h]}$，没有使用 GPL 结果调系数。

| 最高留数 $N$ | 原始 $m_1^{[N]}-m_1$ | 8 阶平均后三矩最大绝对差 |
|---:|---:|---:|
| 32 | $-8.18\,10^{-6}$ | $1.84\,10^{-11}$ |
| 64 | $-6.09\,10^{-7}$ | $4.90\,10^{-14}$ |
| 128 | $-4.41\,10^{-8}$ | $1.72\,10^{-16}$ |
| 256 | $-3.13\,10^{-9}$ | $6.75\,10^{-19}$ |
| 512 | $-2.20\,10^{-10}$ | $2.79\,10^{-21}$ |
| 1024 | $-1.52\,10^{-11}$ | $1.17\,10^{-23}$ |

运行 python src/abmom_spectral.py，生成 results/abmom_spectral.json。计算采用 75 位精度，表中是与第 1、6 节独立闭式比较所得的差值。此处与第 7 节共用留数系数，独立改变了积分顺序和函数表示。多矩对照不证明任意角度的函数恒等式。
