# 次级夸克对之间的 EEC 精确全角度解

取 $Q=1$。初级夸克、反夸克记 $p_1,p_2$，真空极化切口的次级夸克、反夸克记 $p_3,p_4$。本节只计算探测器同时落在 $p_3,p_4$ 的无序对，称为 SS。以下两式已去色，
$$
{\cal E}_{SS}=a^2 C_F T_F n_f B_{SS}
       +a^3 C_F(T_F n_f)^2 C_{SS}+\cdots,\qquad 0<z<1.
$$
省略其他颜色及其他测量对。SS 只在开放区间能单独取四维极限。以下解没有待定边界常数、数值拟合或角度积分。记 $q=\sqrt z$，此节 $q$ 专指这个标量。

## 1. 最终公式

设 $\ell=\log z,\ y=\log(1-z),\ d=\operatorname{Li}_2(z)$，$\Delta f=f(q)-f(-q)$。引入 Nielsen 函数
$$
N(x)=\frac12\int_0^x\frac{\log^2(1-t)}t\,dt
=\zeta_3+\frac12\log^2(1-x)\log x+\log(1-x)\operatorname{Li}_2(1-x)-\operatorname{Li}_3(1-x)\quad(0<x<1),
$$
$$
N(x)=N\!\left(\frac{-x}{1-x}\right)+\tfrac16\log^3(1-x)\quad(-1<x<0).
$$
后式由 $t\mapsto-t/(1-t)$ 得到。所有对数均为实值，所调用多对数的自变量均在 $[-1,1]$。

$$
\begin{aligned}
 T_0&=1,& T_1&=\tfrac12 y-\ell,& T_2&=\ell^2-\ell y-2\zeta_2,\\
 J_0&=\operatorname{arctanh}q,& J_1&=\Delta\operatorname{Li}_2-\ell J_0,\\
 J_2&=\ell^2 J_0-2\ell\,\Delta\operatorname{Li}_2+
 4(\Delta\operatorname{Li}_3-\Delta N)-2(\zeta_2-d)J_0,\\
 K_0&=-y/2,& K_1&=d-\ell K_0,\\
 K_2&=\ell^2 K_0-2\ell d+4\operatorname{Li}_3(z)+(\zeta_2-d)y-2N(z).
\end{aligned}
$$

对 $X=B,C$，结果为
$$
\boxed{X_{SS}(z)=\sum_{j=0}^{j_{\rm max}}
 \left(F_j T_j+\frac{a_j}{q}J_j+\frac{b_j}{z}K_j\right)}.
$$

| $X$ | $j$ | $F_j$ | $a_j$ | $b_j$ |
|---|---:|---|---|---|
| $B$ |0| $(23z-38)/(24z^4)$ | $0$ | $(27z^2-91z+51)/(30z^4)$ |
| |1| $-(2z+11)/(30z^4)$ | $-(3z-1)/(12z^3)$ | $(6z^2-6z+11)/(15z^4)$ |
| $C$ |0| $(1118-619z)/(180z^4)$ | $0$ | $(-258z^2+559z+241)/(225z^4)$ |
| |1| $(759-217z)/(225z^4)$ | $7(3z-1)/(18z^3)$ | $-2(384z^2-544z+319)/(225z^4)$ |
| |2| $2(2z+11)/(45z^4)$ | $(3z-1)/(9z^3)$ | $-4(6z^2-6z+11)/(45z^4)$ |

## 2. 从切割振幅到两个能量变量

记 $k=p_3+p_4,\ d_\Delta=p_3-p_4,\ P=p_1+p_2,\ u=k^2,\ S=P^2$，$A=1-x_1,\ B=1-x_2$，$X=2p_1\cdot d_\Delta,\ Y=2p_2\cdot d_\Delta$。剥去耦合和颜色的初级流为
$$
O^{\alpha\mu}
=\gamma^\alpha\frac{\gamma\cdot(p_1+k)}B\gamma^\mu
-\gamma^\mu\frac{\gamma\cdot(p_2+k)}A\gamma^\alpha.
$$
次级自旋和为 $2(k_\alpha k_\beta-u g_{\alpha\beta}-d_{\Delta\alpha}d_{\Delta\beta})$。由流守恒去掉 $k_\alpha k_\beta$。取 $\bar O=\gamma^0 O^\dagger\gamma^0$，对次级衰变归一化后的标量为
$$
G=\frac{3}{16}(-g_{\mu\nu})(-g_{\alpha\beta}-d_{\Delta\alpha}d_{\Delta\beta}/u)
\operatorname{tr}\!\left[(\gamma\cdot p_1)O^{\alpha\mu}(\gamma\cdot p_2)\bar O^{\beta\nu}\right].
$$
$3/16=(1/8)(3/2)$ 由实胶子归一化及平均次级衰变张量的 $2/3$ 得到。直接缩并给出
$$
\frac{4G}3=(AB-u)(A^{-2}+B^{-2})
 +\frac{2(2+u)S+X^2+Y^2}{AB}
 -\frac{(X/B-Y/A)^2}{u}.
$$

系数 $B$ 的四体相空间可由 $du/(2\pi)$ 乘三体与两体相空间生成。四维无质量两体积分为 $1/(8\pi)$，次级顶角带 $g_s^2 T_F n_f=8\pi^2 a T_F n_f$，结合次级自旋和、两胶子分母及 $3/2$ 补偿后产生 $(2/3)a T_F n_f\,du/u$。三体部分的 $dx_1\,dx_2$ 在固定 $u$ 下换成 $dS\,dB$。令 $t=x_3,v=x_4$，$K=t+v=1+u-S$，$V=K^2-4u$。$B$ 的区间宽度为 $\sqrt V$，在次级静止系的平均 $d\cos\theta_*/2=dt/\sqrt V$，恰好抵消这个宽度。故置换后是 $dt\,dv\,du/u$ 乘初级方向的单位平均。测量 $tv\,\delta(z-u/(tv))/2$ 积去 $u$，得到
$$
 B_{SS}=\frac13\int_0^1dt\int_0^{(1-t)/(1-zt)}dv\,
 \frac{(tv)^2}{u}\langle G\rangle,\qquad u=ztv.
$$
在 $a^3 C_F(T_Fn_f)^2$ 阶，已切开的次级对只能乘剩余单泡的两侧干涉。对一个重整化夸克泡，实部为 $(2/3)a T_F n_f(\ln u-5/3)$，其中 $\int_0^1 6x(1-x)\ln[x(1-x)]\,dx=-5/3$。因而 $C_{SS}$ 在同一积分内乘 $\frac43(\log u-5/3)$。这个固定 $z$ 的权重没有未切开胶子的 SS 测量。泡的 UV 极点已归入重整化，对此测量所有剩余积分在开放角度上局部可积，所以可用四维张量。此论证不适用于只打中一条次级腿的测量。

## 3. 角平均和径向积分

在 $P$ 静止系，$B=(K-\sqrt V\cos\theta)/2$，$D=t-v=X+Y$。定义 $\omega=D^2/V$。固定 $B$ 后，$d_\Delta$ 横于 $\mathbf k$ 的空间分量平方为 $u(1-\omega)$，所以
$$
\bar X=D\left[\frac12-\frac{K-2u}{V}\left(\frac K2-B\right)\right],\qquad
\overline{X^2}=\bar X^2+\frac{S u}2(1-\omega)\left[1-\frac{(K-2B)^2}{V}\right].
$$
$1/2$ 来自 $\overline{\cos^2\phi}$。替换 $Y=D-X$ 后对 $B$ 的有理函数对称，只有常数和两对一、二阶极点。用
$$
\langle B^{-1}\rangle=\langle A^{-1}\rangle=\frac L{K r},\qquad
\langle B^{-2}\rangle=\langle A^{-2}\rangle=\frac1u,\qquad
r=\frac{\sqrt V}K,\quad L=\ln\frac{1+r}{1-r}.
$$
独立自检为 $\omega=1/3$ 时 $\langle G\rangle=2L/r-4+4(1+u)S L/(K^2 r)$。

引入 $h=|t-v|/K$。对称合并后 $dt\,dv=K\,dK\,dh$，$r^2=1-z+zh^2$，
$0<h<1,\ 0<K<2/(1+r)$，$\omega=h^2/r^2$。写成 $K^3\langle G\rangle=\sum_{n=2}^6 P_n K^{n-1}$。其五个系数由上面的方差及 $B$ 平均唯一决定，代码中分别用精确代数和手写多项式实现。令 $P_n=I_n+(3\omega-1)A_n$，$T=(r^2-3)L+6r,\ U=(r^4-2r^2+3)L+2r^3-6r$，有
$$
\begin{aligned}
I_{2:6}&=\left(\frac{4L}r,-\frac{4L}r,\frac{2(2-r^2)L}r-4,
 \frac{(r^2-1)L}r,\frac{(r^2-1)^2L}{4r}\right),\\
A_{2:6}&=\frac1{32r^3}\big(-16T,16T,8U,-4(r^2-1)T,-(r^2-1)^2 T\big).
\end{aligned}
$$
积分径向变量 $K$ 时，$u=(1-r^2)K^2/4$，故 $\log u$ 的每个单项式平均为 $-L-2/n$。令 $c=\sqrt{1-z}$，$H=\sqrt{r^2-c^2}$，则
$$
X_{SS}=\frac1q\int_c^1\frac{dr}{H}\sum_j R_j(r)L^j,\qquad
\sum_j R_j L^j=\frac{(1-r^2)r}{12z^2}\sum_{n=2}^6 \frac{P_n}{n}
\left(\frac2{1+r}\right)^n
\begin{cases}
1 & (B),\\
-\frac43(L+\frac53+\frac2n)& (C).
\end{cases}
$$
对固定 $0<z<1$，在 $r=c$ 只有可积的平方根，在 $r=1$ 有一个 $(1-r)$ 因子乘至多二次对数，$K=0$ 端也是 $K \ln K$ 或更好。由这个表示可直接检查四维化的局部可积性。

## 4. 精确 Hermite 约化与边界项

从最高 $j$ 开始，用 $f_{j_{\rm max}+1}=0$ 和有理恒等式
$$
 R_j-(j+1)H^2 f_{j+1}L'=
 (r^2-c^2) f'_j+r f_j + a_j+\frac{b_j}{r+1}+\frac{m_j}{r-1},
 \qquad F_j=f_j(1).
$$
左侧的重极点逐一以 $f_j\sim(r-r_0)^{-k}$ 消去。上式中导数部分除以 $H$ 就是 $(Hf_j)'$。精确化简后 $r=0$ 的简单极点系数为零，$f_j$ 在 $r=1$ 有限，且 $m_j=(j+1)z F_{j+1}$。这三条性质和残差恒等式都由 §7 的符号脚本检查。保留统一截断 $r_{\rm max}<1$，直到 $H f_j L^j$ 的上边界与 $m$ 项合并再取极限。下端 $H(c)=0$。

令 $p=r+H,\ b_\pm=1\pm q$，有 $dr/H=dp/p$，
$$
L=\log\frac{(p+b_-)(p+b_+)}{(p-b_-)(b_+-p)},\quad
\xi=\log\frac{p-b_-}{b_+-p}-\tfrac12\log\frac{b_-}{b_+},\quad
\frac{q\,dr}{(r-1)H}=-d\xi.
$$
此时 $\xi$ 从 0 增至正无穷，$L=\log[(1+c e^\xi)(1+c e^{-\xi})/z]$，从而
$$
T_j=\lim_{X\to\infty}\left[L(X)^j-j\int_0^X L(\xi)^{j-1}d\xi\right]
$$
给出 §1 的 $T_j$。这里 $T_0=1$，$T_1=\ln(c/z)$，$T_2=T_1^2+2\operatorname{Li}_2(-c)+2\operatorname{Li}_2(-1/c)$，对负实轴用二对数反演即可。这个抵消在积分前已固定有限项。

## 5. 有限核化为经典多对数

剩下的核为 $J_j=\int_c^1 L^j dr/H$ 与 $K_j=q\int_c^1 L^j dr/[(r+1)H]$。因为 $p\mapsto c^2/p$ 保持 $r$ 不变且反转 $dp/p$，可把 $p$ 区间扩成 $(b_-,b_+)$，乘 $1/2$。再令 $p=b_+(1-qx)/(1+qx)$，则
$$
J_j=\int_0^1\frac{q}{1-zx^2}\,\Lambda^j dx,\quad
K_j=\frac12\int_0^1\frac{z}{1-zx}\,\Lambda^j dx,\quad
\Lambda=\log\frac{1-zx}{z x(1-x)}.
$$
这是至多权三的实值 GPL 表示，字母为 $0,1,\pm1/q,1/z$。以下再消去积分。分式对合 $\tau(x)=(1-x)/(1-zx)$ 连同绝对 Jacobian 保持这两个权重不变，$\Lambda=-\ell-\ln x-\ln\tau(x)$。因此线性对数矩仅需 $\int (-\ln x)$，二次对数矩只多出 $\int\ln x\ln\tau(x)$。

设 $\kappa_t=t/(1-tx)$，则 $J$ 对应 $(\kappa_q-\kappa_{-q})/2$，$K$ 对应 $\kappa_z/2$。有 $\int_0^1\kappa_t(-\ln x)^n dx=n!\operatorname{Li}_{n+1}(t)$。定义
$$
D(a,b)=\sum_{n>m\ge1}\frac{a^n b^m}{n^2m},\quad
M(t)=\int_0^1\kappa_t\ln x\ln\tau(x)\,dx=D(t,1/t)-D(t,z/t).
$$
等式直接按幂级数积分。所需特殊值为
$$
\begin{aligned}
D(t,1)&=N(t),\\
D(t,1/t)&=2\operatorname{Li}_3(t)+(\zeta_2-\operatorname{Li}_2(t))\ln(1-t)-N(t),\\
D(t,t)&=N(t)-2N(-t)+N(t^2)-\tfrac34\operatorname{Li}_3(t^2)
  -[\operatorname{Li}_2(t)-\operatorname{Li}_2(t^2)]\ln(1-t).
\end{aligned}
$$
可按 $t\partial_t$ 求导验证。第二式的导数为 $2\operatorname{Li}_2(t)+\ln^2(1-t)/2+t(\operatorname{Li}_2(t)-\zeta_2)/(1-t)$，第三式的导数为 $(\ln^2(1-t)-\operatorname{Li}_2(t^2))/2+[t\operatorname{Li}_2(t)-\operatorname{Li}_2(t^2)]/(1-t)$。两式在 $t=0$ 均取零，$|t|<1$ 内级数绝对收敛。代入 $t=z,\pm q$ 得到 §1 所有有限核。

## 6. 端点

小角使用 $N(x)=\sum_{n\ge1}H_{n-1}x^n/n^2$，$H_n$ 为调和数。计算到 $x^{18}$ 足以保证下面的有限项以及符号脚本中打印到 $z^2$ 的展开。诸 $z^{-k}$（$k\ge2$）逐项相消，留
$$
\begin{aligned}
B_{SS}&=\frac1z\left(\frac{14}{225}-\frac7{120}\ell\right)+\frac{13211}{441000}-\frac{109}{2100}\ell+O(z|\ell|),\\
C_{SS}&=\frac1z\left(-\frac7{90}\ell^2+\frac{1183}{2700}\ell+\frac7{45}\zeta_2-\frac{7012}{10125}\right)
-\frac{109}{1575}\ell^2+\frac{101833}{330750}\ell+\frac{218}{1575}\zeta_2-\frac{27871517}{69457500}
+O(z\ell^2).
\end{aligned}
$$
在 $z\to1$，$F_1(1)=b_0(1)$ 消去对数发散。用 $N(-1)=\zeta_3/8$，$N(1)=\zeta_3$，得
$$
 B_{SS}(1^-)=-\frac58+\frac{29}{60}\zeta_2,\qquad
 C_{SS}(1^-)=\frac{499}{180}-\frac{631}{450}\zeta_2-\frac{53}{45}\zeta_3 .
$$
以上仅属于 SS 切口，不能把这些数用作完整分量的端点。

## 7. 可复算检查

```bash
python data/nlo_ss_derive.py
python tests/test_nlo_ss.py --report
```

- 符号脚本从标量 $G$ 出发，用方位角矩、关于 $B$ 的部分分式和 Hermite 恒等式计算整数表 `data/nlo_ss_coeffs.json`。每行依次是 $F_j,a_j,b_j,m_j$，每项 [降幂整数系数表，分母整数，分母中 $z$ 的次数]。
- `src/nlo_ss.py` 的 `components(z)` 返回 §1 中的两个闭式。`quadrature(z)` 独立执行 §3 的一维积分，并未调用 Hermite 分解或 §5 的多对数结果。
- `results/nlo_ss.json` 的 5 个非退化点直接以复 $4\times4$ Dirac 矩阵数值缩并，用 96 点 Gauss–Legendre 与四个等距方位角做归一化角平均，和 §3 的标量多项式最大相对差约 $1.10\times10^{-14}$。题给 9 点的 33 位一维求积与 60 位闭式的最大相对差小于 $6.85\times10^{-35}$。这些是实测差异，两条路径共用泡的系数与相空间归一化，不能独立检验其整体因子。

