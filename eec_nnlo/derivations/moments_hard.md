# 三阶小角 quark jet 常数的最高味数投影

这里单独使用 [DMZ 1905.01310v1](https://arxiv.org/abs/1905.01310v1) 第 2–5 页式 (6)–(13)、(17)–(20)、(25)–(26) 的 $h=\alpha_s/(4\pi)=a/2$ 约定。令 $F_f=T_F n_f$，每个三阶量的下标 $ff$ 指剥去 $C_F F_f^2$。硬函数矩 $H_{i,n}=\int_0^1 dx\,x^2 H_{i,n}(x)$ 对应 $N=3$，jet 常数 $J_{q,n}(0)$ 对应累积前向 EEC 的 $L=\ln(zQ^2/\mu^2)=0$。采用 [endpoints.md](endpoints.md) 的行列方向与 $\overline{\rm MS}$ 方案。由本节的独立 $d$ 维硬矩计算，加上 [moments_v0.md](moments_v0.md) 的前向接触项，得到
$$
\begin{aligned}
 H_{q,3}^{ff}&=\frac{3452851679}{14580000}-\frac{2119\pi^2}{405}-\frac{8564\zeta_3}{135},
 &H_{g,3}^{ff}&=0,\\
 J_{q,3}^{ff}(0)&=-\frac{2203815863}{7290000}+\frac{19738\pi^2}{2025}-\frac{3832\zeta_3}{27}
 =-376.709123632059848276980\ldots .
\end{aligned}
$$
这是最高味数的一个投影，未求其他颜色或三圈 gluon jet。这里由接触项反推 jet 常数，不能反过来作为该接触项的独立验证。硬矩另与三阶 SIA 文献逐项核对，详见 [moments_sia.md](moments_sia.md)。未找到独立三圈 jet 常数可对照。本计算的另两个重要检查是低阶硬矩匹配和全套质量因子化极点匹配。

## 1. 计算的对象

取 $Q=1$，用 $d=4-2\epsilon$ 维 Born 截面归一。单粒子能谱矩 $D_i$ 对每个属于 $i$ 类的末态粒子测量 $x^2/4$，其中 $i=q$ 包含所有初、次级夸克及反夸克，$i=g$ 包含实胶子。$D$ 指耦合已重整化、尚未做末态 collinear factorization 的量。此时存在质量奇异性。两体末态的权恰为 $1/2$，包含所有纯虚项。使用总截面 $R$ 消去两体，
$$
 D_q+D_g=R/2-E,\qquad
 O_E=\frac12-\sum_i x_i^2/4 .
$$
$E$ 是后面这个权的截面。相比对 $D$ 从头积分，$E$ 中软极限至少抑制一次。$O_E$ 对共线分裂仍敏感，必须保留 $d$ 维。式中 $R$ 在 $\epsilon\to0$ 有限，取其常数和全部极点检验只需物理总截面。使用 $d$ 维 Born 归一不会改变最后的有限硬系数，因为这是所有阶、所有成分相同的乘法因子，在质量因子化后取四维极限。

沿用 [ibp_pp.md](ibp_pp.md) 的切口与相空间归一，传播子 $A,B$，$K=A+B$，$M=AB-u$，$S=1-K+u$，$D_*^2=K^2-4u$。令
$$
 N_\epsilon=\frac{e^{\gamma_E\epsilon}}{\Gamma(1-\epsilon)},\quad
 b=2/3,\quad
 \rho=\frac{2(1-\epsilon)}{3-2\epsilon}
 \frac{e^{\gamma_E\epsilon}\Gamma(1-\epsilon)}{\Gamma(2-2\epsilon)},\quad
 k=\rho\pi\epsilon\cot(\pi\epsilon).
$$
三体树积分为 $T$，四体积分 $X_\lambda$ 的虚度测度为 $u^{-1-\lambda\epsilon}du$，泡的标量系数另外给出。按 $h$ 展开，每阶均取 $C_F F_f^{n-1}$ 后
$$
 E_1=2T,\quad E_2=4(bT/\epsilon+\rho X_1),\quad
 E_3=8\big[b^2 T/\epsilon^2+2\rho(b X_1-k X_2)/\epsilon\big].
$$
四体树的耦合反项乘 $2b/\epsilon$。剩余一泡干涉为 $-2k u^{-\epsilon}/\epsilon$，其中包含时间样实部。各阶三体贡献仅为树及其耦合反项，原因见 [bubbles.md](bubbles.md)。

## 2. 保留 $d$ 维的角矩

令 $p_a,p_b$ 为初级，$p_c,p_d$ 为次级，$q$ 是总动量，$k_g=p_c+p_d$。定义 $H^{\alpha\beta}$ 为初级辐射张量，采用 [ibp_pp.md](ibp_pp.md) 的 Born 归一，把四维 $1/8$ 推广为 $1/[4(d-2)]$，并已投影光子。于是
$$
\begin{aligned}
 F_\epsilon&=-g_{\alpha\beta}H^{\alpha\beta}
  =(1-\epsilon)M(A^{-2}+B^{-2})+\frac{2(1+u)S-2\epsilon M}{AB},\\
 H_{qq}&=q_\alpha q_\beta H^{\alpha\beta}
  =\frac{(A-B)^2 S}{2 A^2 B^2}+\frac{SM}{(1-\epsilon)AB}.
\end{aligned}
$$
第二式可直接把辐射流沿 $q$ 收缩。在外线间，该流成为
$$
 (1/B-1/A)\gamma^\mu-2(p_b^\mu/B-p_a^\mu/A)(\gamma\cdot q).
$$
平方后交叉项由无质量 Dirac 方程消去，最后一项用
$\operatorname{tr}[(\gamma\cdot p_a)(\gamma\cdot q)(\gamma\cdot p_b)(\gamma\cdot q)]=2M$。

写 $r=p_c-p_d$，在 $k_g$ 静止系令 $m=d-1$，$G=m(F_\epsilon-H_{rr}/u)/(m-1)$。对 $m$ 维单位方向二阶、四阶矩的分母分别是 $m,m(m+2)$。由 $x_c-x_d=2q\cdot r$ 和 $k_{g,\alpha}H^{\alpha\beta}=0$ 得到
$$
 \langle G(x_c-x_d)^2\rangle=\frac{(m+1)F_\epsilon D_*^2-8u H_{qq}}{(m-1)(m+2)} .
$$
因此
$$
\begin{aligned}
 T&=N_\epsilon\int_{A,B>0,K<1}dA\,dB\,[S AB]^{-\epsilon}F_\epsilon
 \left[\frac12-\frac{(1-A)^2+(1-B)^2+K^2}4\right]_{u=0},\\
 X_\lambda&=N_\epsilon\int dA\,dB\,du\ [S M]^{-\epsilon}u^{-1-\lambda\epsilon}\left\{
 F_\epsilon\left[\frac12-\frac{(1-A)^2+(1-B)^2+K^2/2}4\right]
 -\frac{\langle G(x_c-x_d)^2\rangle}8\right\}.
\end{aligned}
$$
三体式中所有含 $u$ 的量均置零。四体域为 $0<A,B<1,\max(0,K-1)<u<AB$。它与前向接触项计算的四维矩使用同一 kinematics，但这里不减 $z^{\nu-1}$，三体测量也必须和四体测量分开。

## 3. 相空间单项式

三体用 Dirichlet 积分。四体按 $A^i B^j u^p$ 展开，交换 $A,B$ 使 $i\le j$。对 $j\ge0$，令 $u=At,B=t+(1-A)(1-t)y$，则 $A,t,y$ 是独立单位区间，$M=A(1-A)(1-t)y$，$S=(1-A)(1-t)(1-y)$。得到
$$
 \sum_{l=0}^j\binom jl
 B(i+p+1-(1+\lambda)\epsilon,l+2-2\epsilon)
 B(p+j-l-\lambda\epsilon,l+2-2\epsilon)
 B(l+1-\epsilon,1-\epsilon).
$$
对 $j<0$ 实际只出现 $i=j=-1,p>0$，此时积分在四维正则。在 $b X_1-k X_2$ 中只需 $X_\lambda$ 的常数和线性项，其中显含 $\epsilon$ 的公共项严格相消。余下的 $\ln u$ 矩由 [moments_v0.md](moments_v0.md) 第 1 节的 $q=p+\nu$ 表达式求导。因此不需要对正则项额外引入超几何展开。分项结果为
$$
\begin{aligned}
 (D_q+D_g)^{ff}_3={}&\frac{92}{135\epsilon^3}
 -\frac{4198}{2025\epsilon^2}
 +\frac{-287327/121500+49\pi^2/270}{\epsilon}\\
 &+\frac{841952951}{3645000}-\frac{79069\pi^2}{16200}-\frac{2738\zeta_3}{45}+O(\epsilon).
\end{aligned}
$$

## 4. 质量因子化和低阶检验

采用 [endpoints.md](endpoints.md) 的 timelike 矩 $\gamma_p=\gamma_p^{[0]}$，$D=Z H(\epsilon)$，$Z=1+\sum h^n Z_n$ 只含极点。由 $\beta_d(h)\partial_h Z=-Z\gamma$，$\beta_d=-\epsilon h-\sum_{p\ge0}\beta_p h^{2+p}$，可得
$$
 n\epsilon Z_n=\gamma_{n-1}+\sum_{i=1}^{n-1}Z_i[\gamma_{n-1-i}-i\beta_{n-1-i}].
$$
$H_0=(1/2,0)^T$。用 DMZ 附件 anc/EECsmallz 的矩检验。三阶仅需要 $\gamma_2$ 的 quark 列。第一阶的 $D_{g,1}$ 由三体 $T$ 把权改为 $K^2/4$，再乘 2。减去 $-7/(12\epsilon)$ 后，
$$
 H_{g,1}(\epsilon)/C_F=-71/48+\epsilon(-865/192+49\pi^2/144)
 +\epsilon^2(-10475/768+175\zeta_3/36+497\pi^2/576)+O(\epsilon^3).
$$
在这条颜色序列上，$n=2,3$ 的实胶子末态只有三体树的耦合反项，故 $D_{g,n}=(4/(3\epsilon))^{n-1}D_{g,1}$，已剥色。递推也给出 $Z_n H_0+Z_{n-1}(0,H_{g,1})^T$ 的 $g$ 分量完全等于该式，因而 $H_{g,2}^{f}=H_{g,3}^{ff}=0$。在第三阶，$Z_1 H_2$ 没有目标颜色，$(1,1) Z_2 H_1$ 的该投影为
$$
 \left[\frac{8}{15\epsilon^2}-\frac{8}{25\epsilon}\right]\frac{H_{g,1}(\epsilon)}{C_F}.
$$
再扣除 $(1,1)Z_3 H_0$ 即得本节开头的 $H_{q,3}^{ff}$。用程序检验从一阶到三阶每阶所有极点，残差均为零。前两阶 $H_q+H_g$ 分别是 $161/24$ 和 $-8530817/216000+59\pi^2/180+8\zeta_3$，与 DMZ 附件逐项一致。

## 5. 小角匹配

三阶累积量在 $L=0$ 仍包含 jet 自变量位移 $2\ln x$。在目标颜色上，低阶交叉项只剩 $J_{g,2} H_{g,1}$，DMZ 演化给
$$
 J_{g,2}(L)|_{F_f^2}=8L^2/15-272L/75-16\pi^2/45+9376/1125 .
$$
从前面的三体树固定 $x=K$，取 $A=x t$，积分 $0<t<1$，$D_{g,1}(x)/C_F$ 的能量矩密度在除去 $x^2$ 后为
$$
 \frac{N_\epsilon}2 x^{-1-2\epsilon}(1-x)^{-\epsilon}
 [(1+(1-x)^2-\epsilon x^2)B(-\epsilon,-\epsilon)-2x^2 B(1-\epsilon,1-\epsilon)] .
$$
取有限项得到 $H_{g,1}(x)/C_F=[1+(1-x)^2]\ln[x^2(1-x)]/x$。在 $N=3$ 处的零、一、二阶导数为
$$
 -71/48,\qquad31/16-7\pi^2/72,\qquad -13501/3456+49\pi^2/432+7\zeta_3/6.
$$
前两项和 DMZ 比较。由此
$$
 \mathcal X=\int dx\,x^2 J_{g,2}(2\ln x)H_{g,1}(x)\big|_{ff}
 =-1405957/40500+112\zeta_3/45+2983\pi^2/2025 .
$$
$\mathcal X/8$ 精确复现 [EMV 2012.07859v2](https://arxiv.org/abs/2012.07859v2) 附件 anc/EEC_zTo0.m 的小角 delta 中该颜色已给出的交叉项，转换程序见 src/endpoints_import.py。利用本项目 $a^3$ 约定的 $V_{0,3}^{ff}$，
$$
 H_{q,3}^{ff}+H_{g,3}^{ff}+J_{q,3}^{ff}(0)/2
 =8 V_{0,3}^{ff}-\mathcal X
 =52043159/607500-242\pi^2/675-672\zeta_3/5 .
$$
这也确定附件占位符在 $a^3$ 系数中的组合 $8h_g+8h_q+4j_q$ 为上式右端的八分之一。扣除上面独立求得的硬矩后即得 $J_{q,3}^{ff}(0)$。复现运行 python src/moments_matching.py 和 python src/moments_hard.py，见 results/moments_matching.json、results/moments_hard.json 与 data/moments_hard.log。

## 6. 由独立硬矩发现的展开深度问题

最初对单个 beta 函数的有理因子统一只取到 $\epsilon^2$。反例为 $i=-1,j=p=l=0$ 的四体单项式。前两个 beta 函数各有一阶极点，第三个 $B(1-\epsilon,1-\epsilon)$ 的有理因子 $1/(1-2\epsilon)$ 必须包含 $8\epsilon^3$，因为还要乘泡的 $1/\epsilon$。三体项也有类似情况。此前所有极点与低阶硬函数均已通过，三阶有限项却遗失有理数。旧日志 data/moments_hard_truncated_failure.log 仅用来复现这一失败。src/moments_hard.py 的 beta 已把有理部分展开到三次，乘 $\log\Gamma(1+x)$ 产生的级数时保持整体所需的深度。修正后第三阶硬矩与独立 SIA 附件逐项一致。这一变化不涉及 [moments_v0.md](moments_v0.md) 中的前向接触项。
