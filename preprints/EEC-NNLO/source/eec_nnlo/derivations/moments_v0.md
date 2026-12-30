# 最高味数小角接触项的解析计算

采用 [conventions.md](conventions.md) 与 [endpoints.md](endpoints.md) 的全区间加号处方。下标 $ff$ 指取出 $C_F(T_F n_f)^2$ 的系数。这里用 [bubbles.md](bubbles.md) 的重整化核、可分辨的四体测量和已知总截面，而无需全角度曲线或三圈小角 jet 常数作输入。结果为
$$
\boxed{V_{0,3}^{ff}=\frac{7738451}{1215000}+\frac{2257\pi^2}{16200}
-\frac{742}{45}\zeta_3=-12.07644420815218990411123116\ldots .}
$$
以下给出解析推导。独立积分全角度曲线得到的数值见 [endpoints_ps.md](endpoints_ps.md)。两条路线共用振幅与总截面。这里用了能量和动量和规则的线性组合 $1-z$，故这一守恒关系不再提供额外的验证。

## 1. 先投影再减小角奇异项

取 $Q=1$，初级为 $a,b$，次级为 $c,d$。使用 [moments.md](moments.md) 的 $u=s_{cd}$、$A=1-x_a$、$B=1-x_b$、$K=A+B$、$S=1-K+u$、$M=AB-u$、$D^2=K^2-4u$ 和角核 $G$、平均 $F=\langle G\rangle$。在实切口定义解析调节的密度
$$
 D_\nu(z)=\int_0^1dA\int_0^1dB\int_{\max(0,K-1)}^{AB}du\ u^{\nu-1}
 \left\langle G\sum_{i<j}\tfrac12x_ix_j\delta(z-z_{ij})\right\rangle .
$$
调节量 $\nu$ 是在泡的色散关系给出有限减除以后所用的 Mellin 参数，不替代原问题的 $\epsilon$。先取小正实部 $\nu$。逐事例动量守恒给
$$
 H=\int_0^1 dz\,(1-z)D_\nu(z)=\int dA\,dB\,du\ u^{\nu-1}
 \left\{\left[\frac12-\frac{x_a^2+x_b^2+K^2/2}4\right] F
 -\frac18\langle G(x_c-x_d)^2\rangle\right\}.
$$
自关联已经从不同粒子对的权中扣除。用球面二阶、四阶矩
$\langle n_i n_j\rangle=\delta_{ij}/3$，
$\langle n_i n_j n_k n_l\rangle=(\delta_{ij}\delta_{kl}+\delta_{ik}\delta_{jl}+\delta_{il}\delta_{jk})/15$
得
$$
 \langle G(x_c-x_d)^2\rangle=\frac{2D^2}5\bigl(F-\frac{S}{AB}\bigr)
 -\frac{2SM}5\bigl(\frac{2u}{AB}-\frac{K^2}{A^2B^2}\bigr).
$$
这一步消去所有测量分母。具体地，$A^m B^n u^p$ 的积分为
$$
 {1\over q}\left[{1\over (m+q+1)(n+q+1)}
 -\int_{K>1}dA\,dB\,A^m B^n(K-1)^q\right],\qquad q=p+\nu .
$$
取 $m\le n$。若 $n\ge0$，按 $1-B$ 二项展开后，括号内的二重积分为
$\sum_{j=0}^n(-1)^j\binom{n}j j!/[(q+1)_{j+1}(q+j+2+m)]$。其中 $(q+1)_{j+1}$ 是上升阶乘。若 $n<0$，以 $s=K-1$ 作变量，$s<A<1$，对 $A$ 部分分式后只需 $d(q)=\int_0^1ds\,s^q(-\ln s)/(1+s)$ 和有理项。对 $(-1,-1),(-2,-1),(-2,-2)$，三个二重积分分别为 $2d(q),1/q-2qd(q),-1+2/q+2q(q-1)d(q)$。交错级数给出 $d(\nu)=\zeta_2/2-3\nu\zeta_3/2+21\nu^2\zeta_4/8+O(\nu^3)$，用 $d(q)+d(q-1)=1/q^2$ 移位。所得
$$
 H=\frac{67}{80\nu^2}-\frac{419}{160\nu}+\frac{1301}{256}+\frac{\pi^2}{60}
 +\nu\left(-\frac{274369}{34560}-\frac3{10}\zeta_3-\frac{11\pi^2}{360}\right)+O(\nu^2).
$$
此式的二阶极点来自先积分后展开。目标是开区间系数按加号延拓的 $1-z$ 矩。令
$$
 D_\nu(z)\big|_{\rm LP}=z^{\nu-1}(P_\nu+S_\nu+L_\nu\ln z).
$$
$P$ 来自 PS，$S,L$ 来自 SS，PP 在前向没有领先幂。背端加号因权重在 1 为零可直接积分，前端只减去测试函数在 0 的值。由 $\int_0^1z^{\nu-1}dz=1/\nu$ 及其导数，
$$
 W_\nu=H-\frac{P_\nu+S_\nu}{\nu}+\frac{L_\nu}{\nu^2}.
$$
若漏去这项变换，即使使用已知开区间的三个小角对数系数，也会丢失 $\nu$ 展开高一阶的有限量。

## 2. SS 的小角投影

在 [nlo_ss.md](nlo_ss.md) 第 3 节的径向积分中取 $h=|x_c-x_d|/K$，$p=(1-h^2)/4$，$u=z p K^2$，$l=-\ln(zp)$。在 $z\to0$ 下，径向积分上限 $1+O(zp)$，五个幂次只剩三项，
$$
 S_\nu+L_\nu\ln z=\int_0^1 dh\,\frac{p^{1+\nu}}2
 \left[\left(\frac1{2+2\nu}-\frac1{3+2\nu}\right)(4l+(3h^2-1)(l-3))
 +\frac{2l-4+(3h^2-1)(l/2-1)}{4+2\nu}\right].
$$
$h$ 的端点只带可积的对数。利用 $\int_0^1p^{1+\nu+j}dh=B(2+\nu+j,2+\nu+j)$ 及其导数，保留 $S_\nu$ 到 $\nu^2$、$L_\nu$ 到 $\nu^3$。

## 3. PS 的小角投影

本节的变量为 [endpoints_ps.md](endpoints_ps.md) 约定。$t=x_a, A=1-t, U=zAt/(1-zt), V=t-U, u=Ar\lambda$，$0<t,r,\lambda<1$。四个 PS 配对之和的测量因子为 $2t^2A^2r/(1-zt)^3$，它乘 $d t\,dr\,d\lambda\,\lambda^{\nu-1}(Ar)^\nu G_\phi$。写 $W_z=V+Ar/(1-zt)$，$W=W_0=t+Ar$，$h=r/W$，$y=1-h$，$x=2h-1$。

共线区域可精确改写为 $\lambda=U\ell/(W_z+U\ell)$。方位平均分母为
$$
 \frac{UW_z}{W_z+U\ell}\sqrt{(1-\ell)^2+4\ell r/W_z}.
$$
故保留领先项时可以用 $d=\sqrt{1+2x\ell+\ell^2}$，包括 $h\to0,\ell\to1$ 的角落，因为 $W_z/W=1+O(z)$ 一致成立。代入上述 $G_\phi$ 中的 $R,T,N$，取 $z^{1-\nu}D_\nu$ 的首项，得到
$$
\begin{aligned}
 P_\nu={}&\frac32\int_0^1dt\int_0^1dr\ t A r\,(A^2 t h)^\nu\int_0^\infty d\ell\,\ell^{\nu-1}
 \left\{\frac{2A(1-2r+2r^2)+4t/A+4r}{d}\right.\\
 &\left.\quad+\frac{8rW}{A\ell}\left(\frac1d-\frac12\right)
 -\left(\frac{4rW}{A\ell}+4r+\frac{2Ar\ell}W\right)\frac{1+\ell}{d^3}\right\}.
\end{aligned}
$$
这里 $U/W_z=O(z)$ 一致成立。在 $0<\operatorname{Re}\nu<1$，大 $\ell$ 端合并后的被积函数为 $O(\ell^{\operatorname{Re}\nu-2})$，小 $\ell$ 的额外 $1/\ell$ 项相消。可以在 $\ell=1$ 处分割，对 $\ell^{\nu-2}$ 项减回其零点值执行解析延拓，纯幂项的上下两半相消。对固定 $t,r$ 远离共线区域的部分至多产生开区间 $z^0$ 的对数。重叠处 $\ell\simeq1,h\simeq0$，$d^{-3}$ 积分至多增强 $1/h$，它的系数含 $r$ 或 $r/W=h$。$d^{-1}$ 只有 $\ln h$。外因子 $tAr$ 可积，亦消去 $1/A$。等价地，保留精确 $\lambda$ 变换，将 $\ell$ 分到 $(0,1/2),(1/2,2),(2,\infty)$ 三段。在前两段展开的余项获得一个 $z$ 因子，在末段把首项与精确式之差按 $\min(1,z\ell)$ 分割估计，积分至多为 $O(z^{1-\operatorname{Re}\nu})$。这也说明为何小角加号减项以外的部分可作 Laurent 展开。

设 $K_s=\int_0^\infty d\ell\,\ell^{s-1}/d$，$J_s=\int_0^\infty d\ell\,\ell^{s-1}(1+\ell)/d^3$。将 $d^{-1}$ 以 $4y\ell/(1+\ell)^2$ 展开再用 beta 积分，或直接对 $\ell^s/d$ 和 $\ell^{s-1}d$ 分部积分，得
$$
 \begin{aligned}
 K_s&=\pi\csc(\pi s)\,{}_2F_1(s,1-s;1;1-h),\\
 J_s&=(1-s)K_s-yK_s',\qquad J_{s+1}=sK_s-yK_s',\\
 K_{s-1}&=-xK_s+2hy K_s'/(1-s),\qquad
 hyK_s''-xK_s'-s(1-s)K_s=0 .
 \end{aligned}
$$
撇号表示 $\partial_h$。从而花括号积分精确化为 $p K_\nu+qK_\nu'$，
$$
\begin{aligned}
 p&=2A(1-2r+2r^2)+4t/A+4r\nu-2Ah\nu+4rW[-2y+\nu(2y-x)]/A,\\
 q&=(4r+2Ah)y+4rW[-xy+2\nu hy/(1-\nu)]/A .
\end{aligned}
$$
改用 $A,h$，令 $b=1-Ah$，则 $r=th/b$，$W=t/b$，前因子含 Jacobian 后为 $3 t^3 A h/(2b^3)$。将它乘以 $p,q$，以 $b$ 展成有限 Laurent 多项式。余下 $A$ 积分
$$
 I_m=\int_0^1dA\frac{A^{2\nu}(1-A)^\nu}{(1-Ah)^m},\quad
 m(1-h) I_{m+1}=\left[(h-2)(1-m)+\nu(2h-3)\right]I_m+(2+3\nu-m)I_{m-1}
$$
来自对 $A^{1+2\nu}(1-A)^{1+\nu}/b^m$ 求导。$I_{m\le0}$ 直接二项式展开。四个剩余结构
$K_\nu I_0,K_\nu hI_1,K_\nu'I_0,K_\nu'hI_1$ 的有理系数存于 data/moments_pslp.json，另有公因子 $h^\nu$。

$W_1=h I_1/I_0$ 满足
$$
 W_1'=\frac{1+3\nu}{1-h}-\nu\left(\frac3h+\frac1{1-h}\right)W_1,\qquad W_1(0)=0 .
$$
对 $H_1=\nu h^\nu K_\nu$ 用上面的二阶方程和 $H_1(1)=\pi\nu/\sin(\pi\nu)$ 确定在 1 正则的解。采用 $G_{b\mathbf w}(h)=\int_0^h dt\,G_{\mathbf w}(t)/(t-b)$ 的 GPL 号数，
$$
 H_1=1+\nu^2(G_{10}-G_{00})+\nu^3(2G_{100}-2G_{000}+2\zeta_3)+O(\nu^4).
$$
直接求导给 $h(1-h)H_1'=-\nu^2\ln h-\nu^3\ln^2h+O(\nu^4)$。把 $W_1$ 也逐阶迭代，乘积用 shuffle 展开。化简后有理系数只剩 $h$ 的 Laurent 幂。每项按 [moments.md](moments.md) 同样的原函数 $(h^n-1)/n$ 递推，分项的零端点取有限部，合并后无幂发散。常数由 0、1 字母的重量不超过 5 的 MZV 及 shuffle 恒等式化简。用到 $\zeta(4,1)=2\zeta_5-\zeta_2\zeta_3$，$\zeta(3,2)=3\zeta_2\zeta_3-11\zeta_5/2$，$\zeta(2,3)=9\zeta_5/2-2\zeta_2\zeta_3$ 及对偶。结果为
$$
 P_\nu=\frac3{4\nu}-\frac{47}{16}
 +\nu\left(\frac{3367}{576}+\frac{5\pi^2}{24}\right)
 +\nu^2\left(-\frac{10871}{864}-9\zeta_3+\frac{55\pi^2}{96}\right)+O(\nu^3).
$$

## 4. 匹配和检查

$S_0=7/75,L_0=-7/80$，故 $W_\nu$ 的二阶极点为 $67/80-3/4-7/80=0$，实际计算得到
$$
 W_\nu=\frac{23}{48\nu}-\frac{68741}{96000}-\frac{33\pi^2}{160}
 +\nu\left(\frac{5125207}{1440000}+\frac{181\zeta_3}{20}-\frac{873\pi^2}{1600}\right)+O(\nu^2).
$$
用 [moments.md](moments.md) 的泡链线性映射 $\mathcal B_n$，再取
$V_{0,n}=r_n/2-\mathcal B_n[W_\nu]$，其中 $r_n$ 同样只取 $C_F(T_F n_f)^{n-1}$ 的系数。$n=1,2$ 复现 $13/48,-751777/432000+11\pi^2/80+2\zeta_3$。$n=3$ 得本节开头的值。作为独立小角检验，直接对 $z^\nu(P_\nu+S_\nu+L_\nu\ln z)$ 用同一映射得到
$$
 z C_{ff}\big|_{\rm LP}=\frac{23}{90}\ln^2 z-\frac{8867}{2700}\ln z+\frac{\pi^2}{10}+\frac{88031}{9000}.
$$
三阶全部三项和低阶项分别与 src/endpoints.py 从因子化产生的结果作符号相减，均为零。复现执行 python src/moments_pslp.py 再执行 python src/moments_v0.py，结果含 $P,S,L,H,W$ 的 Laurent 系数，见 results/moments_v0.json。其他颜色的 $V_{0,3}$ 尚未由此得到。
