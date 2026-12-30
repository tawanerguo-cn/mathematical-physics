# 辐射胶子上两圈 Abelian 夸克真空极化的切口和双初级角分布

## 结果和定义

沿用[约定](conventions.md)及[带测量三体积分](ibp_pp.md)。取 \(f=T_Fn_f\)，提取 \(a^3 C_F^2 f\)，\(a=\alpha_s/(2\pi)\)，除以 CDR 两体 Born 总截面。电磁流耦合初级 \(q\bar q\)，由它们辐射的虚胶子带总动量 \(k\)。只取次级夸克矢量流的一次 QCD 修正中的 Abelian 色项，即额外胶子只在次级 \(Q\bar Q\) 线上虚交换或只从该线实发射。约定把对应的 \(-\beta_1/(8\epsilon)\) 树级耦合反项的 \(C_F f\) 部分全部计在这里。

记 \(u=k^2/Q^2\)，\(L=\ln(\mu^2/Q^2)\)。当测量对次级衰变完全包容时，相对于带质量的初级辐射核，次级谱分布及其局域反项为
\[
 \boxed{\mathcal K(u;L)=\left[\frac1u\right]_{+,[0,1]}
 + \left(4\zeta_3-\frac{55}{12}-L\right)\delta(u)}.
\]
这里 \(\int_0^1[1/u]_+ g(u)du=\int_0^1[g(u)-g(0)]du/u\)，正端点 delta 取完整权重 1。这个 delta 表示无质量的辐射胶子，**不会把 EEC 限制到零角或背对背**。对于所有能量探测器，未分辨极限乘的是完整的 \(A(z)/C_F\)。对可分辨的次级探测器，除该项外还需要有偏振关联的测量差。

双初级探测器 PP 的结果为
\[
 \boxed{C^{\rm ab}_{PP}(z;L)=-Q_1(z)
  +\left(4\zeta_3-\frac{55}{12}-L\right)Q_0(z)
  =\frac32 B_{PP}(z;0)+\left(4\zeta_3-\frac{35}{12}-L\right)A_{PP}(z)}.
\]
本页 \(A_{PP}, B_{PP}\) 分别已剥去 \(C_F,C_F f\)。\(Q_0,Q_1\) 是前页 \(Q(\nu,0)\) 在 \(\nu=0\) 的常数和线性系数。适用域 \(0<z<1\)，无需拟合。两种写法中的常数不同，原因是 NLO 有 \(-10/9\) 的单泡局域系数。见 [abvp.json](../results/abvp.json) 的 closed/coefficients，按键对应的单项式乘值相加，lt、L2z、zeta2 表示 \(\ln(1-z),\operatorname{Li}_2(z),\zeta_2\)。[abvp.py](../src/abvp.py) 的 pp(z,L=0) 保留任意精度。

## 1. 颜色、归一化和横向投影

以切开的次级两体树为基准。\(s=k^2>0\)，\(p,r\) 为次级夸克、反夸克，\(k=p+r\)。求和迹
\[
 -g_{\mu\nu}\operatorname{tr}[(\gamma\cdot p)\gamma^\mu(\gamma\cdot r)\gamma^\nu]=2(d-2)s.
\]
流守恒及对次级方向积分使张量正比于 \(-g^{\mu\nu}+k^\mu k^\nu/s\)，单个横向分量需除以 \(d-1\)。乘两体相空间 \((4\pi)^\epsilon\Gamma(1-\epsilon)s^{-\epsilon}/[8\pi\Gamma(2-2\epsilon)]\)、\(ds/(2\pi)\)、传播子 \(s^{-2}\)、\(g_s^2 f\)，包含 \(\overline{\rm MS}\) 维数因子，得
\[
 a f e^{L\epsilon} \rho_\epsilon du\, u^{-1-\epsilon},\qquad
 \rho_\epsilon=\frac{2(1-\epsilon)}{3-2\epsilon}
 \frac{e^{\gamma_E\epsilon}\Gamma(1-\epsilon)}{\Gamma(2-2\epsilon)}
 =\frac23\left(1+\frac53\epsilon+O(\epsilon^2)\right).
\]
此处已求和次级味，\(\operatorname{tr}(t^at^{a'})=T_F\delta^{aa'}\)。初级发射给 \(a C_F\) 和生产相空间，次级一次修正再给 \(a C_F\)。没有额外两侧切口因子，虚实干涉中的 2 已纳入下文 \(r_V\)。次级 \(Q,\bar Q,g\) 彼此可区分。以味数多项式抽取独立的次级味和，在同味终态先保留直接项平方并利用相同粒子因子消去重复标记，交换干涉须另计。

固定次级流颜色 \(a\)，额外实胶子颜色 \(b\)，两张图的色结构为 \(t^a t^b\) 与 \(t^b t^a\)，令其运动学部分为 \(J_1,J_2\)。除以切口树的色迹并求和 \(b\)，得到
\[
 C_F |J_1+J_2|^2-C_A\operatorname{Re}(J_1J_2^*).
\]
只保留第一项。虚顶点的 \(t^b t^a t^b=(C_F-C_A/2)t^a\) 同样取 \(C_F\)。由此得到与色单态矢量流相同的自旋核。对 \(J_1+J_2\)，将任一矢量顶点与其入射动量收缩，用 \(\gamma\cdot l=S_0^{-1}(p+l)-S_0^{-1}(p)\) 使相邻传播子消去，两图抵消。虚交换的协变规范纵向部分同理约成无外部尺度的积分，与无质量外腿自能一起在纯维数正规化中为零。此 Abelian 投影对规范参数不敏感。保留单个色序图或把同样的论证直接用于 \(C_A\) 部分均不成立。

## 2. 次级矢量流的一圈虚修正

以 \(a C_F (\mu^2/s)^\epsilon\) 为单位定义虚、实两个相对系数 \(r_V,r_R\)。取 \(D_0=l^2,D_1=(l-p)^2,D_2=(l+r)^2\)，\(a_1=p-l,b_1=-r-l\)。在 Feynman 规范，顶点分子除树迹为
\[
 \frac{-\operatorname{tr}[(\gamma\cdot p)\gamma^\alpha(\gamma\cdot a_1)\gamma^\mu
 (\gamma\cdot b_1)\gamma_\alpha(\gamma\cdot r)\gamma_\mu]}{2(d-2)s}.
\]
凡带 \(D_1,D_2\) 的项约去分母后为外部光锥泡或无尺度积分。取商环 \(D_1=D_2=0\)，三种点积
\((p\cdot b_1)(a_1\cdot r),(p\cdot a_1)(b_1\cdot r),(p\cdot r)(a_1\cdot b_1)\)
依次为 \(-(s+D_0)^2/4,-D_0^2/4,-s^2/4\)。利用 \(d\) 维三伽马收缩，分子降为
\[
 -2s+(d-8)D_0-2D_0^2/s.
\]
移位 \(l\to l'+p\)，由两个泡分母的交换对称性，\(\int D_0/(D_1D_2)=-(s/2)I_2(s)\)。这一步得到 \(-2s I_3(s)-(3+2\epsilon)I_2(s)\)。以 \(d^dl/(i\pi^{d/2})\) 积分，\(\Gamma_* = \Gamma(1+\epsilon)\Gamma^2(1-\epsilon)/\Gamma(1-2\epsilon)\)，则
\[
 I_2=\frac{\Gamma_* (-s-i0)^{-\epsilon}}{\epsilon(1-2\epsilon)},\qquad
 I_3=-\frac{\Gamma_* (-s-i0)^{-1-\epsilon}}{\epsilon^2}.
\]
第二式可由三角形的两个参数幂 \(x^{-1-\epsilon}y^{-1-\epsilon}\) 在单纯形直接积分得到。取两倍实部并换耦合后
\[
 r_V=-\frac{2-\epsilon+2\epsilon^2}{\epsilon^2(1-2\epsilon)}
 e^{\gamma_E\epsilon}\Gamma_*\cos(\pi\epsilon).
\]
时间样相位的实部必须保留。遗漏它会在虚、实和中留下错误的 \(\pi^2\) 有限项。

## 3. 次级实切口和极点

取次级三体衰变的 \(x=s_{Qg}/s,y=s_{\bar Qg}/s,w=s_{Q\bar Q}/s=1-x-y\)，三者均为正。次级角方向对 PP 不可见，得到
\[
 r_R=\frac{e^{\gamma_E\epsilon}}{\Gamma(1-\epsilon)}
 \int_{x,y>0,\ x+y<1}dx\,dy\, (xyw)^{-\epsilon}
 \left[(1-\epsilon)(x/y+y/x)+\frac{2w}{xy}-2\epsilon\right].
\]
对每项用 Dirichlet 积分 \(\int x^{a-1}y^{b-1}w^{c-1}dx\,dy=\Gamma(a)\Gamma(b)\Gamma(c)/\Gamma(a+b+c)\)，先取 \(\epsilon<0\)，再亚纯延拓，得
\[
 r_R=\frac{e^{\gamma_E\epsilon}\Gamma^2(1-\epsilon)}{\Gamma(3-3\epsilon)}
 \left(\frac4{\epsilon^2}-\frac{12}{\epsilon}+10-4\epsilon\right).
\]
定义 \(c_\epsilon=\rho_\epsilon(r_V+r_R)\)，则
\[
 \begin{aligned}
 r_V&=-2/\epsilon^2-3/\epsilon-8+7\pi^2/6
 +\epsilon(-16+7\pi^2/4+14\zeta_3/3)+O(\epsilon^2),\\
 r_R&=2/\epsilon^2+3/\epsilon+19/2-7\pi^2/6
 +\epsilon(109/4-7\pi^2/4-50\zeta_3/3)+O(\epsilon^2),\\
 r_V+r_R&=3/2+\epsilon(45/4-12\zeta_3)+O(\epsilon^2),\\
 c_\epsilon&=1+\epsilon(55/6-8\zeta_3)+O(\epsilon^2).
 \end{aligned}
\]
程序逐项核对到 \(\epsilon^2\)，与 [Gehrmann-De Ridder 等 hep-ph/0403057v2](https://arxiv.org/pdf/hep-ph/0403057v2) 正文第 9、12 页（PDF 10、13）式 (4.6)、(4.29) 一致。原文用 \(N-1/N=2C_F\)，因此其方括号必须乘 2 才是这里的比值。

三体无质量胶子外腿上的无尺度二圈插入取零。由 [Del Duca 等 1606.03453v2](https://arxiv.org/pdf/1606.03453v2) 第 3 页（PDF 4）式 (2.8)–(2.10) 或本项目[树反项](ibp_pp.md)，\(a_0\) 中的三阶系数为 \(\beta_0^2/(4\epsilon^2)-\beta_1/(8\epsilon)\)。\(\beta_1\vert_{C_F f}=-4 C_F f\)，故本子类的三体反项是 \(+\delta(u)/(2\epsilon)\)。\(\beta_0^2\) 没有 \(C_F f\)，对低阶 \(C_F f\) 次级实树再作耦合重整也不产生所需的额外 \(C_F\)。在初级线上出现的 \(C_F^2\) NLO 图乘 \(\beta_0\vert_f\) 属于另一子类。

生产核整体带 \(e^{L\epsilon}\)，括号内为
\[
 \frac{\delta(u)}{2\epsilon}+e^{2L\epsilon}c_\epsilon u^{-1-2\epsilon}.
\]
由 \(u^{-1-2\epsilon}=-\delta(u)/(2\epsilon)+[1/u]_++O(\epsilon)\) 得开篇分布。若物理上限 \(u_{\max}<1\)，将权重延为上限以上取零，或在改为上限 \(u_{\max}\) 的加号时显式加 \(\ln u_{\max}\,\delta(u)\)。没有这个上限补偿会改变有限结果。

## 4. 传播子符号的独立核对

[Baikov、Chetyrkin 和 Kühn 0906.2987v1](https://arxiv.org/pdf/0906.2987v1) 第 1–2 页式 (1)–(6)、(15)、(19) 取 \(\Pi_{\mu\nu}=(k_\mu k_\nu-g_{\mu\nu} k^2)\Pi\)，\(R=12\pi\operatorname{Im}\Pi\)，耦合为 \(\alpha_s/\pi\)。其三色一味的 \((4\pi)^2\Pi_{1,0}=55/3-16\zeta_3\)，对数项为 \(4\ln(\mu^2/(-k^2-i0))\)。只存在一个内胶子色迹，除去 \(N_c C_F=4\)，换成 \(f C_F\) 后乘 \(g_s^2(\alpha_s/\pi)/(4\pi)^2=a^2\)。所以在剥色的 propagator 上，矢量流标量常数为 \(55/12-4\zeta_3\)。

相对传播子修正为负的矢量流标量。可用谱号直接判定。若相对修正记作 \(P\)，切口为 \(-\operatorname{Im}[P(u)/(u+i0)]/\pi\)，则 \(P=-\Pi\) 才给出 \(u>0\) 的正切口。再取 \(x=-k^2/Q^2>0\)，将正谱延拓到 \(u>1\)，在核上作用试验函数 \(x/(x+u)\)，有
\[
 \int_0^1\frac{x/(x+u)-1}{u}du+
 \int_1^\infty\frac{x}{u(x+u)}du=\ln x.
\]
加上开篇局域项，正好等于 \(-\Pi\)。[abvp_check.json](../results/abvp_check.json) 在 \(x=0.1,1,7\) 对两个积分作直接数值求积，验证延拓符号。该核不是串联两个一次泡，不能再乘双切口或取反号。

## 5. 测量、极点表及可复算结果

在 PP 上，\(Q(2\epsilon,\epsilon)\) 的定义已含 \(-2\epsilon\) 归一化。三个贡献依次为
\[
 \mathrm{VV}=\frac{e^{L\epsilon}Q(0,\epsilon)}{2\epsilon},\quad
 \mathrm{RV}=-\frac{e^{3L\epsilon}\rho_\epsilon r_V Q(2\epsilon,\epsilon)}{2\epsilon},\quad
 \mathrm{RR}=-\frac{e^{3L\epsilon}\rho_\epsilon r_R Q(2\epsilon,\epsilon)}{2\epsilon}.
\]
令 \(Q(0,\epsilon)=A+\epsilon A_1+\dots\)，\(Q(2\epsilon,\epsilon)=A+\epsilon(A_1+2 Q_1)+\epsilon^2 X_2+\epsilon^3 X_3+\dots\)。[逐极点表](../results/abvp.json) 的 symbolic/PP_Laurent 保留这些符号。\(\epsilon^{-4}\) 各自为零，\(\epsilon^{-3}\) 的 VV、RV、RR 是 \((0,2A/3,-2A/3)\)，二阶在四、五体之间抵消，单阶留 \(-A/2\) 与三体反项相消。这里的 \(A\) 指 \(A_{PP}\)。总和对任意 \(X_2,X_3,A_1\) 无依赖。\(-Q_1\) 是质量加号作用于四维 PP 权重所得。

对所有探测器，若先用固定 \(k\) 的树级次级二体归一化分布作基准，记 \(\mathcal A=A/C_F\)，\(\mathcal B_f\) 为通常 NLO 中 \(C_F f\) 的去色系数，则可写
\[
 C^{\rm ab}(z;L)=\tfrac32\mathcal B_f(z;0)+(4\zeta_3-35/12-L)\mathcal A(z)+\mathcal D(z).
\]
\(\mathcal D\) 在衰变张量层面定义为次级实三体的带测量积分减去其包容比值 \(r_R\) 乘树级二体的带测量积分，均与同一生产张量缩并。由于一圈无质量矢量流顶点只乘树张量，虚项在此差中消失。该表达应先在维数正规化下合并。两者在未分辨极限的能量和与母腿一致，因此 PP 有 \(\mathcal D=0\)。PS、SS 的差需保留偏振及相对方向，本文件不计算它们。固定 \(u\) 的局部减除若仅对实三体用各向同性方向代替树张量，不能保证正确。

\(L=0\) 时 \(C^{\rm ab}_{PP}(1/2)\simeq-0.73217037702142621\)。对 \(\tau=1-z\)，\(l=\ln\tau\)，
\[
 C^{\rm ab}_{PP}(0^+)=\frac{40\zeta_3-77}{200},\quad
 \tau C^{\rm ab}_{PP}=-l^2+(7/4-4\zeta_3)l-34\zeta_3/3-\pi^2/2+1093/72+o(1).
\]
用已验证的 Mellin 递推求得
\[
 6\int_0^1 z(1-z) C^{\rm ab}_{PP}(z)dz=-383/36+14\zeta_3/3.
\]
另两矩见结果表。九个角点上，闭式与直接质量减除在 38 位工作精度下，所见最大绝对差为 \(2.86\times10^{-35}\)。在 54 位精度直接对未展开的 \(Q\) 作 Euler 积分与能量求积，分别取 \(\epsilon=-10^{-2},-10^{-9},-10^{-10}\)，包含三项原始极点，最后两次线性外推。在 \((z,L)=(0.05,0),(0.5,0),(0.9,0),(0.5,1.2)\) 所见最大绝对差为 \(6.23\times10^{-17}\)。前者校验有限角积分，后者校验极点相消和尺度。两者共享次级比值，独立常数检验见第 4 节。

可在项目根目录执行

```bash
python src/abvp.py
python src/abvp_check.py
python tests/test_abvp.py -v
```

本划分用纯维数正规化和 \(\overline{\rm MS}\)，规定低阶反项归属后有明确含义。在整体有限的结果中仍可在子类之间转移一对符号相反的有限 \(A(z)\) 倍数。更换耦合方案、在切口与硬振幅间移动有限项、改变加号上限都会改变孤立的局域系数。已经采用完整 UV 重整的三体 [ibp_raw.json](../results/ibp_raw.json) 时，必须先取出本页归属的那一项再合并。初级辐射的修正、内部交换胶子的泡、同味交换及其余色结构未包含在本计算内。
