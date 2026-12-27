# 最高味数项在每个小角幂次上都达到单对数上界

考虑无质量 QCD 的矢量流 \(e^+e^-\) 湮没，取 \(z=(1-\cos\chi)/2\)、\(L=\log z\)、\(a=\alpha_s^{\overline{\mathrm{MS}}}(Q)/(2\pi)\)、\(f=T_Fn_f\)。用 Born 截面归一化，取 \(dz\) 谱。只讨论 \(0<z<1\) 的普通函数，端点接触项和加分布处方不在命题内。以下取出非单态电荷结构 \(\sum_i e_i^2\)，固定 \(m=k-1\ge0\)，记
\[
 F_m(z)=[a^{m+1}C_F f^m]\frac{1}{\sigma_0}\frac{d\Sigma}{dz},
 \qquad
 F_m(z)=\sum_{j\ge0} L^j F_{m,j}(z),\qquad
 F_{m,j}(z)=\sum_{n=-1}^\infty F_{m,j;n}z^n .
\]

**定理。** 对每个整数 \(m\ge0\) 和每个整数 \(n\ge-1\)，
\[
 F_{m,j;n}=0\quad(j>m),\qquad F_{m,m;n}\ne0 .
\]
在充分小的正 \(z\) 上，各列 Laurent 级数收敛，没有半整数幂。特别地，N³LO 的 \(C_F f^3\) 项在每个 \(z^n\) 上都含有非零的 \(\log^3 z\)，也都没有更高次对数。其他颜色需要另行分析。

证明分两步。先保留切开夸克泡后的两个独立探测方向，证明虚度矩只有 \(1,z^\nu\) 两种幂依赖，另有一项 \(\nu z^\nu L\)。这给出对数上界。再从 NLO 取出两类探测对的单对数系数 \(P_n,S_n\)，证明
\[
 \boxed{F_{m,m;n}=d^{m-1}(P_n+m S_n),\qquad d=\frac23,\quad m\ge1}
 \tag{1}
\]
且括号内的组合在整数 \(m\ge1\) 上没有零点。

## 1. 最高味数的切口和虚度矩

非单态前向图中的两个电流插在同一条夸克线上。每个额外独立味迹至少要两个强顶点，接到初级线至少还需两个。第 \(m+1\) 阶一共只有 \(2m+2\) 个强耦合幂。达到 \(m\) 个额外味迹时，每条费米圈恰好接两条胶子线，连通性把整图固定为同一根胶子线上的串联真空极化泡。交换同味线会丢掉一次独立味求和。矢量单态的两个源圈各至少需要三个强顶点，两个胶子的源圈在电荷共轭下相消，能量测量保持这一对称性。因此单态在固定电荷因子下至多含 \(n_f^{k-3}\)，不进入本命题。

开角切口可以留下无质量外胶子，也可以切开链中一个泡。只有初级夸克和反夸克的两体末态只给端点。串联线的所有泡有相同的动量 \(k_g\)，其虚度写作 \(u=k_g^2/Q^2\)。切泡时，两侧未切泡的乘积要对切口位置求和。令 \(c=5/3\)，在 \(u>0\) 处每个未切泡的两侧因子为 \(dfa\,(\log u-c\pm i\pi)\)。标量归一化和有限常数来自
\[
 \int_0^1 [x^2+(1-x)^2]dx=d,\qquad
 6\int_0^1 x(1-x)\log[x(1-x)]dx=-c .
\]
对 \(m\ge1\)，去掉 \(d^m\) 后，切开一个泡的谱权重正好为
\[
 \frac{(\log u-c+i\pi)^m-(\log u-c-i\pi)^m}{2\pi i\,u}
 =\left.\partial_\nu^m
 \left[e^{-c\nu}\frac{\sin\pi\nu}{\pi}u^{\nu-1}\right]\right|_{\nu=0}.
\]
等号左边是幂差除以两底数之差，逐项展开即为各切口位置的和。

在 \(u=0\) 处，这个公式使用时间样传播子的分布边值
\([(-u-i0)^{\nu-1}-(-u+i0)^{\nu-1}]/(2\pi i)\)。对 \(\Re\nu>0\) 它是
\((\sin\pi\nu/\pi)u_+^{\nu-1}\)，延拓到 \(\nu=0\) 给出 \(\delta(u)\)。因而无质量外胶子的切口也已包括。令 \(\mathcal D(u,z)\) 表示剥去标量谱权重后的真实衰变测量密度，定义
\[
 \mathcal I(\nu,z)=\int_0^1 u^{\nu-1}\mathcal D(u,z)\,du,\qquad
 \mathcal Q(\nu,z)=e^{-c\nu}\frac{\sin\pi\nu}{\pi}\mathcal I(\nu,z).
\]
于是
\[
 \boxed{F_m(z)=d^m\,\partial_\nu^m\mathcal Q(0,z).} \tag{2}
\]
这里和下文对第一个变量求导。式 (2) 按固定阶解释，不需要对耦合级数求和。

共线时两条次级腿与同一初级腿的能量权相加恰为母腿的能量权，次级对彼此的关联落在 \(z=0\)。归一化的衰变张量积分则还原胶子的横向极化和。因此 \(u=0\) 的开角测量为三体树。应用分布边值时可先减去该共线值，只对减去的常数使用 \(1/\nu\) 极点。第 3、4 节给出减后积分在 \(\nu=0\) 附近的可积余量，保证任意有限次虚度对数矩存在。

另一种核对是令 \(D=4-2\epsilon\)，把全维衰变张量除以同维的包容割泡，令 \(Q_\epsilon(v)\) 为带 \(\sin(\pi v)/\pi\) 而未乘 \(e^{-cv}\) 的全维矩。单泡给
\(f_\epsilon=6e^{\gamma_E\epsilon}\Gamma(1+\epsilon)\mathrm B(2-\epsilon,2-\epsilon)=1+c\epsilon+O(\epsilon^2)\)。
在最高味数项，裸泡与耦合反项的二项展开为
\[
 \frac{d^m}{\epsilon^m}
 \sum_{j=0}^m(-1)^j\binom mj f_\epsilon^j Q_\epsilon(-j\epsilon).
\]
这正是对 \(f_\epsilon^{-v/\epsilon}Q_\epsilon(v)\) 的后向差分。共线极点由正弦抵消，有限差分只保留四维函数的第 \(m\) 阶导数。

这里需要 \(Q_\epsilon(\nu)\) 在 \((\epsilon,\nu)=(0,0)\) 的联合正则性。可先固定一个充分小的实 \(z>0\)，无须在 \(D\) 维预先交换小角展开和减除。以下用第 2 至 4 节的变量说明。

按未测两体系统分解后，全维测度相对四维多出 \([t^2y^2z(1-z)w]^{-\epsilon}\)，除去割泡的总谱密度再乘 \(u^\epsilon\)，只略去在 \(\epsilon=0\) 正则的纯维数因子。在 PS 项里方位测度还多 \([\lambda(1-\lambda)]^{-\epsilon}|\sin\phi|^{-2\epsilon}\)。因 \(u=Ar\lambda\)，\(\lambda^{-\epsilon}\) 恰抵消。于是潜在的共线极点仍来自 \(\lambda^{\nu-1}\)。

在固定的实运动学上，有 \(|G_D|\le C/(AB)\)。先在足够多的偶整数维验证这个界。Ward 恒等式使次级自旋和成为横向子空间内的正投影乘常数，故有 \(0\le G_D\le C_D F_D\)。初级辐射流的两个平方项中，\(A^{-2}\) 的迹分子含 \(A\) 或 \(u\)，\(B^{-2}\) 的情形相同。用 \(u\le AB\)，以及干涉项分母 \(AB\)，得到所需的界。把与维数有关的纯标量归一化提出以后，自旋迹是 \(D\) 的有界次数多项式。在有限个偶整数维对同一组四维动量作插值，即得复维数邻域的一致界。

在 PS 项中写 \(\xi=\sqrt{v/\rho}\)。当 \(\xi\le1/2\) 时，
\[
 B/U=\frac{1+\xi^2-2\sqrt{1-h}\,\xi\cos\phi}{1+\rho\xi^2}
\]
一致远离零。\(AU G_D\) 是 \(\xi\) 的有界次数有理函数。去掉可去的零端极点后，剩下的非恒定分母是上式分子和 \(1+\rho\xi^2\) 的有限次幂。用区间上多项式的有限维范数等价，函数的一致界也控制导数。因此减掉 \(\xi=0\) 的值后余项为一致的 \(O(\xi)\)。外区用 \(B\ge \mu h/2\) 及 \(\mu\ge U\)。式 (4) 换元后的前因子 \(Jr/(AU)\) 至多为 \(C_z tr\)，再乘 \(1/h=W/r\) 仍有界。在小复邻域内只多 \(\rho^{-\delta}\) 和各端点的有限个小负幂，\(\delta>0\) 可任意取小，故仍可积。加回的常数部分只有一个 \(1/\nu\) 极点。

PP 有 \(w=u\)，以 \(r=1\) 值作同一减除。初级迹的有理式和一次导数按 3.1 节的分母界控制。SS 用 \(AB\ge u=zty\) 即可，它没有 \(\nu=0\) 极点。这些估计在略大的参数邻域仍成立，所以容许有限次参数微分。正弦消去唯一可能的简单极点，给出联合正则性。最后 \(f_\epsilon^{-\nu/\epsilon}\) 在固定对数分支下有正则极限 \(e^{-c\nu}\)，故 (2) 中的后向差分极限成立。

[Schindler 等的传播子计算，式 (2.11)–(2.14)](https://arxiv.org/pdf/2305.19311#page=8)给出相关的时间样边值。该文在式 (2.11) 后将探测对象限于初级对和母胶子。下面的 \(\mathcal D\) 还包括切泡产物的方向和自旋关联，这一点决定了式 (1) 中的 \(mS_n\)。

## 2. 带自旋的角测量

以下将四动量除以 \(Q\)，用 \(Q^2=1\) 的单位。初级腿标为 \(1,2\)，次级腿标为 \(3,4\)，令 \(x_i=2p_i\cdot Q\)、\(s_{ij}=2p_i\cdot p_j\)、\(k_g=p_3+p_4\)。暂记
\[
 A=1-x_1,\quad B=1-x_2,\quad S=1-A-B+u,\qquad
 X=2p_1\cdot(p_3-p_4),\quad Y=2p_2\cdot(p_3-p_4).
\]
初级辐射流为
\[
 V^{\mu\alpha}=\gamma^\alpha\frac{\not p_1+\not k_g}{B}\gamma^\mu
 -\gamma^\mu\frac{\not p_2+\not k_g}{A}\gamma^\alpha .
\]
令 \(H^{\alpha\beta}=-\operatorname{tr}(\not p_1 V^{\mu\alpha}\not p_2\bar V_\mu^{\ \beta})/8\)。以 \(r_g=p_3-p_4\) 表示衰变方向，次级自旋迹正比于
\(k_{g\alpha}k_{g\beta}-ug_{\alpha\beta}-r_{g\alpha}r_{g\beta}\)。
利用 \(k_g\) 的 Ward 恒等式以及 \(\langle r_{g\alpha}r_{g\beta}\rangle=(k_{g\alpha}k_{g\beta}-ug_{\alpha\beta})/3\)，得到
\[
 \begin{split}
 F&=-g_{\alpha\beta}H^{\alpha\beta}
 =(AB-u)(A^{-2}+B^{-2})+\frac{2(1+u)S}{AB},\\
 G&=\frac32(F-H_{r_g r_g}/u),\\
 \frac43 G&=(AB-u)(A^{-2}+B^{-2})
 +\frac{2(2+u)S+X^2+Y^2}{AB}
 -\frac{(X/B-Y/A)^2}{u}.
 \end{split} \tag{3}
\]
只有对 \(3,4\) 的完整衰变球作平均时才有 \(\langle G\rangle=F\)。

令两条实测腿的能量分数为 \(t,y\)，其余两腿的总质量平方为 \(w=1-t-y+zty\)。有标号四体相空间可以按任意剩余对作两体分解，留下 \(dt\,dy\,dw\) 和剩余对静止系的单位球面平均。测量把 \(s_{ij}\) 固定为 \(zty\)，雅可比 \(ty\) 乘无序对权重 \(ty/2\)。于是
\[
 \mathcal I=\int_0^1 dt\int_0^{(1-t)/(1-zt)}dy\,\frac{(ty)^2}{2}
 \left[w^{\nu-1}F_{12}
 +4\left\langle u^{\nu-1}G\right\rangle_{24}
 +(zty)^{\nu-1}\langle G\rangle_{12}\right]. \tag{4}
\]
三项依次是两个初级探测器（PP）、初次级混合探测器（PS）和两个次级探测器（SS）。PS 取实测 \(1,3\) 后乘四种等价标号。SS 中 \(u=zty\)。式 (4) 中的 \(1,4,1\) 涵盖全部六个无序对。

## 3. PP 和 PS 的小角解析分解

取 \(D_z=1-zt\)、\(A=1-t\)、\(y=Ar/D_z\)、\(0<r<1\)，设 \(J=t^2A^2/(2D_z^3)\)。下文的全纯性指在足够小的 \((\nu,z)\) 复邻域中成立。带 \(z^\nu\) 的式子先在实 \(z>0\) 推导，再单独延拓其系数。

### 3.1 PP 不产生角对数

PP 的虚度为 \(u=A(1-r)\)，积分为
\[
 \mathcal I_{\rm PP}=\int_0^1dt\,dr\,
 \frac{[A(1-r)]^\nu}{1-r}\,Jr^2 F.
\]
这里 \(B=[(1-z)t+A(1-r)]/D_z\)，\(AB-u=(1-z)ty\)。在小复圆盘中 \(|B|\) 与 \(t+A(1-r)\) 一致可比。将式 (3) 代入，\(Jr^2F\) 及其对 \(r\) 的一阶导数一致有界。最强的分母导数受 \(t^3/[t+A(1-r)]^3\) 控制。减去 \(r=1\) 的值后，余项给出一重 \(1-r\)；加回的积分为端点值乘 \(A^\nu/\nu\)。所以 \(\mathcal Q_{\rm PP}\) 全纯。

### 3.2 PS 的原始方位平均

PS 仍用 \(t,r\)，另设
\[
 U=\frac{ztA}{D_z},\quad W=t-U+y,\quad W-r=\frac{(1-z)t(1-r)}{D_z},
 \qquad u=Ar\lambda,\quad 0<\lambda<1.
\]
在剩余对 \(2,4\) 的静止系，\(\lambda\) 是腿 \(3,4\) 夹角的半角正弦平方。由该系的球面余弦定理，
\[
 \begin{split}
 \mu&=U(1-\lambda)+W\lambda,\qquad
 B=\mu-2\sqrt{U(W-r)\lambda(1-\lambda)}\cos\phi,\\
 \Delta&=\mu^2-4U(W-r)\lambda(1-\lambda),\\
 P&=2rU+u,\quad Q_r=r(2-\lambda),\quad X=P-B,\quad Y=A(Q_r-1).
 \end{split}
\]
用 \(\langle B^{-1}\rangle_\phi=\Delta^{-1/2}\)、\(\langle B^{-2}\rangle_\phi=\mu\Delta^{-3/2}\)，写 \(G_\phi=\langle G\rangle_\phi\)，则
\[
 \begin{split}
 \frac43G_\phi={}&
 \frac{2\mu-2P-2(2+u)}A-\frac{u}{A^2}-\frac{Q_r^2}u\\
 &+\frac{1}{\sqrt\Delta}
 \left[A+\frac{2(2+u)(1-A+u)+P^2+Y^2}{A}+\frac{2Q_rP}u\right]
 -\frac{\mu}{\Delta^{3/2}}\left(u+\frac{P^2}u\right),\\
 \mathcal I_{\rm PS}={}&
 \int_0^1dt\,dr\,4Jr(Ar)^\nu
 \int_0^1 \lambda^{\nu-1}G_\phi\,d\lambda .
 \end{split} \tag{5}
\]
在 \(\lambda=0\)，三个显式 \(1/u\) 项的留数之和为
\(-[Q_r-P/U]^2=0\)。代入下一项得到
\[
 G_\phi(0)=\frac32[r^2+(1-r)^2]
 \left(\frac AU+\frac UA+\frac{2(t-U)}{AU}\right).
\]
其中 \(4\int_0^1(3/2)r[r^2+(1-r)^2]dr=2\)，恰为三体中两种夸克与胶子配对的总重数。

### 3.3 三个积分区间

令
\[
 v=\frac{\lambda}{1-\lambda},\quad
 \rho=\frac UW,\quad h=\frac rW,\quad
 W_0=t+Ar,\quad h_0=\frac r{W_0}.
\]
在所有外点 \(0<t,r<1\)，有
\[
 W=W_0[1+O(z)],\qquad h=h_0[1+O(z)],\qquad
 \rho=z\,\frac{tA}{W_0}[1+O(z)] .
\]
误差对小复 \(z\) 一致，\(0<h_0\le1\)，\(0<tA/W_0\le1\)。这保证正实小角下 \(2\rho<1/2\)。测度变为
\(\lambda^{\nu-1}d\lambda=v^{\nu-1}(1+v)^{-1-\nu}dv\)。

**内区 \(0<v<2\rho\)。** 置 \(v=\rho x\)，则
\[
 \mu=\frac{U(1+x)}{1+\rho x},\qquad
 \sqrt\Delta=\frac{U d_x}{1+\rho x},\qquad
 d_x^2=(1-x)^2+4hx,\qquad
 u=\frac{AUhx}{1+\rho x},\quad P=U\left(2r+\frac{Ahx}{1+\rho x}\right).
\]
内区积分提出 \(\rho^\nu/(AU)\)，余下的核为 \(x^{\nu-1}(1+\rho x)^{-1-\nu}AU G_\phi\)。当 \(x\le1/2\)，\(xAU G_\phi\) 正则且常数项因式 (5) 的留数抵消而为零。\(AU G_\phi\) 和它的一阶 \(x\) 导数一致有界，这里用到 \(r^2/|h|\le C\)。扣去 \(x=0\) 的核系数后只留下可积余项和一个简单的 \(1/\nu\) 极点。

当 \(1/2\le x\le2\)，有
\[
 |AU G_\phi|\le C(1+|d_x|^{-1}+|d_x|^{-3}),\qquad
 |d_x^2|\ge c_0[(1-x)^2+h_0] .
\]
右端积分至多为 \(C'/h_0\)。这一步同时控制了 \(r\to0,x\to1\) 的窄峰。内区只产生 \(z^\nu\) 一支，极点由 \(\sin\pi\nu\) 抵消。

**中区 \(2\rho<v<1/2\)。** 记 \(p=\rho/v\)。有
\[
 \sqrt\Delta=\frac{Wv}{1+v}\sqrt{(1-p)^2+4hp},\quad
 u=\frac{AWhv}{1+v},\qquad
 P=Wv\left(2rp+\frac{Ah}{1+v}\right).
\]
将式 (5) 中的 \(U\) 写为 \(Wvp\)。在 \(z=0\)，对每个 \(0\le h_0\le1\)，根式内关于 \(p\) 的两个零点都在单位圆上。因而对充分小的复 \(z\)，函数
\[
 (1+v)^{-1-\nu}AWvG_\phi=\sum_{i,j\ge0}c_{ij}v^ip^j
\]
在 \(|p|,|v|\le 0.65\) 一致全纯有界。显式 \(1/h\) 只以 \(r^2/h\) 等有界组合出现。逐项积分，除去 \(1/(AW)\)，每项为
\[
 c_{ij}\rho^j
 \frac{(1/2)^{\nu+i-j-1}-(2\rho)^{\nu+i-j-1}}
 {\nu+i-j-1}. \tag{6}
\]
仅 \(i=j+1\) 可产生简单 \(\nu\) 极点。上限项含整数幂 \(\rho^j\)，下限项含 \(\rho^\nu\rho^{i-1}\)，最多一重角极点。两组级数可分开求和。上限项的几何因子是 \((1/2)^i(2|\rho|)^j\)，下限项在提出 \(\rho^{\nu-1}\) 后是 \((2|\rho|)^i(1/2)^j\)，均被上述复圆盘的 Cauchy 界控制。乘上 \(\sin\pi\nu\) 后两支各自正则。

**外区 \(v\ge1/2\)。** 此处 \(|\rho/v|\) 一致小，\(AWG_\phi\) 有界且对 \(z\) 全纯。测度在无穷远按 \(v^{-2}dv\) 衰减，只贡献普通 Taylor 级数。

最后须保证外层 \(t,r\) 积分不再产生新支。取 \(0<\delta<1/6\)、\(|\nu|\le\delta\)。把两支分别乘 \(z\)，取出 \(z^\nu\) 后，最坏的外权来自内区，
\[
 \frac{|z|\,4|J|r}{A|U|}\,\frac1{h_0}
 \lesssim \frac{tr}{h_0}=tW_0,\qquad
 |(Ar)^\nu(\rho/z)^\nu|
 \lesssim (Ar)^{-\delta}(tA)^{-\delta}.
\]
该上界可积。中区下限用 \(W\rho=U\) 得到相同估计，上限和外区可直接用 \(W_0\ge t\)。固定实 \(z>0\) 时，在式 (5) 中将 \(G_\phi\) 减去 \(G_\phi(0)\)，上述内区的一阶余量和其余两区的估计也允许用 \(\lambda^{-1-\delta}\) 加权。若按固定 \(u\) 作共线减除，还要补上 \(Ar<u<1\) 的常值积分，至多多出 \((Ar)^{-\delta}/\delta\) 的权重，仍可积。PP 的补区间同理。这样既验证了式 (2) 的端点配对，也得到
\[
 \mathcal Q_{\rm PS}=H_{\rm PS}(\nu,z)+z^\nu C_{\rm PS}(\nu,z),
 \qquad zH_{\rm PS},\ zC_{\rm PS}\ \text{全纯}. \tag{7}
\]

## 4. SS 的额外一次对数

对式 (4) 的最后一项令
\[
 K=t+y,\qquad h=\frac{|t-y|}{K},\qquad
 R^2=1-z(1-h^2),\quad \omega=h^2/R^2,\quad
 \Lambda=\log\frac{1+R}{1-R}.
\]
两种能量次序合并后 \(dt\,dy=K\,dK\,dh\)，\(0<h<1\)，\(0<K<2/(1+R)\)，
\(u=z(1-h^2)K^2/4\)。在初级对的静止系，\(B\) 在 \(K(1-R)/2\) 和 \(K(1+R)/2\) 之间均匀分布，\(A=K-B\)。先按方位角平均，记 \(D=t-y,\ V=K^2R^2\)，则
\[
 \bar X=D\left[\frac12-\frac{K-2u}{V}\left(\frac K2-B\right)\right],
 \quad
 \overline{X^2}-\bar X^2=\frac{Su}{2}(1-\omega)
 \left[1-\frac{(K-2B)^2}{V}\right],
 \quad Y=D-X .
\]
后一项来自横向投影的 \(\langle\cos^2\phi\rangle=1/2\)。对 \(B\) 只需
\(\langle B^{-1}\rangle=\Lambda/(KR)\)、\(\langle B^{-2}\rangle=1/u\)
及 \(A,B\) 对称性。按式 (3) 合并后，
\[
 K^3\langle G\rangle_{12}=\sum_{j=2}^6 \mathcal P_j K^{j-1},\qquad
 \mathcal P_j=I_j+(3\omega-1)D_j .
\]
以下两行按 \(j=2,\ldots,6\) 排列，令 \(T=(R^2-3)\Lambda+6R\)，\(U_s=(R^4-2R^2+3)\Lambda+2R^3-6R\)，则
\[
 \begin{split}
 (I_j)&=\left(\frac{4\Lambda}R,-\frac{4\Lambda}R,\frac{2(2-R^2)\Lambda}R-4,
 \frac{(R^2-1)\Lambda}R,\frac{(R^2-1)^2\Lambda}{4R}\right),\\
 (D_j)&=\frac1{32R^3}\left(-16T,16T,8U_s,-4(R^2-1)T,-(R^2-1)^2T\right).
 \end{split} \tag{8}
\]
径向积分因而是初等的，
\[
 \mathcal I_{\rm SS}=\frac1{8z}\int_0^1(1-h^2)
 \left(\frac{z(1-h^2)}4\right)^\nu
 \sum_{j=2}^6\frac{\mathcal P_j}{j+2\nu}
 \left(\frac2{1+R}\right)^{j+2\nu}dh. \tag{9}
\]
在 \(z^\nu\) 之外，唯一显式的角对数来自
\(\Lambda=2\log(1+R)-L-\log(1-h^2)\)。
\(R,1+R\) 在小复圆盘一致远离零，\((1-h^2)^{1-\delta}(1+|\log(1-h^2)|)\) 可积。式 (9) 在 \(\nu=0\) 没有极点，因此正弦保留一个零点，
\[
 \mathcal Q_{\rm SS}=\nu z^\nu [E_s(\nu,z)+L D_s(\nu,z)],
 \qquad z E_s,\ z D_s\ \text{全纯}. \tag{10}
\]

### SS 的 NLO 单对数系数

记 \(S(z)=F^{\rm SS}_{1,1}(z)=dD_s(0,z)\)。由式 (8)、(9) 构造
\[
 g(R,h)=\sum_{j=2}^6\frac{[\Lambda]\mathcal P_j}{j}
 \left(\frac2{1+R}\right)^j,\qquad
 S(z)=-\frac1{12z}\int_0^1(1-h^2) g(R,h)\,dh .
\]
这里 \([\Lambda]\) 表示取 \(\Lambda\) 的一次系数。令 \(M=-\log(1-z)\)、\(U_z=\operatorname{atanh}\sqrt z/\sqrt z\)，结果为
\[
 \boxed{S(z)=\frac{2z+11}{30z^4}
      -\frac{1-3z}{12z^3}U_z
      -\frac{6z^2-6z+11}{30z^5}M .} \tag{11}
\]

下列有理恒等式可直接复核式 (11)。将偶函数积分延到 \([-1,1]\) 并除以二。置
\[
 Y_0=1-zx^2,\quad V_0=1-2zx+zx^2,\quad W_1=1-zx,\quad
 R=V_0/Y_0,\quad h=(1-2x+zx^2)/Y_0 .
\]
当 \(x\) 从 0 到 1 时，\(h\) 从 1 到 \(-1\)，\(dh/dx=-2R/Y_0\)。新密度 \(J_s=-(1-h^2)R g/(12zY_0)\) 满足
\[
 J_s+\frac{1-3z}{12z^3Y_0}+\frac{6z^2-6z+11}{30z^4 W_1}
 =\frac{d}{dx}\frac{P_*(x)}{60z^4 W_1^2 V_0^3}.
\]
可用低阶到高阶的有理递推代替长分子。记左端为 \(G_*\)，从 \(P_*(0)=0\) 开始，用
\[
 W_1 V_0 P_*'-(2W_1'V_0+3W_1V_0')P_*
 =60z^4 W_1^3V_0^4G_*
\]
比较 \(x^0,\ldots,x^{12}\)。右端为 12 次多项式，第 \(i\) 步求 \(x^{i+1}\) 系数时只需除以 \(i+1\)。代入式 (8) 得 \(x^{11},x^{12},x^{13}\) 三项均为零，\(P_*(1)=2(2z+11)(1-z)^5\)。剩下两项分别积分为 \(U_z\) 和 \(M/z\) 乘相应前因子。

## 5. 各阶对数的关系

由 PP、式 (7) 和式 (10)，令 \(H=\mathcal Q_{\rm PP}+H_{\rm PS}\)，\(C=C_{\rm PS}+\nu E_s\)，则
\[
 \boxed{\mathcal Q(\nu,z)=H(\nu,z)+z^\nu[C(\nu,z)+\nu L D_s(\nu,z)]},
 \qquad zH,\ zC,\ zD_s\ \text{在原点联合全纯}. \tag{12}
\]
将式 (12) 代入式 (2)，每一次 \(\nu\) 微分至多产生一次 \(L\)。SS 本身含 \(L\)，同时含一重 \(\nu\)，所以总次数仍不超过 \(m\)。对 \(1\le j\le m\)，精确地有
\[
 F_{m,j}(z)=d^m\binom mj\left[
 \partial_\nu^{m-j}C(0,z)+j\,\partial_\nu^{m-j}D_s(0,z)\right]. \tag{13}
\]
因此固定 \(m-j\) 后，除去 \(d^m\binom mj\) 的系数是 \(j\) 的仿射函数。记 \(P(z)=F^{\rm PS}_{1,1}(z)=dC(0,z)\)，式 (11) 的 \(S(z)=dD_s(0,z)\)。在 \(j=m\) 时取 \(P_n=[z^n]P(z)\)、\(S_n=[z^n]S(z)\)，即得式 (1)。

## 6. 由公开的 NLO 谱确定 \(P_n,S_n\)

[Dixon 等的 NLO 结果，式 (7)、(8)、(10)](https://arxiv.org/pdf/1801.03219#page=3)及[补充材料式 (15a)](https://arxiv.org/pdf/1801.03219#page=8)使用 \(d\cos\chi\) 谱，换为 \(dz\) 后有
\(P(z)+S(z)=[L]\,2B_{N_f}(z)\)。
令 \(V_z=\operatorname{Li}_2(z)+M^2/2\)。式 (15a) 中四个可能有单对数的基函数
\(g^{(1)}_2,g^{(2)}_2,g^{(2)}_3,g^{(3)}_1\)
的 \(L\) 系数依次为 \(1,M,-2\sqrt z\,U_z,-2(V_z+\zeta_2)\)。这可由二重对数的反射公式和原文定义直接读出。减去式 (11) 后，
\[
 P(z)=-\frac{\sum_{i=0}^8 a_i z^i}{45(1-z)z^4}
      +\frac{M\sum_{i=0}^8 t_i z^i}{15z^5}
      +(V_z+\zeta_2)\sum_{i=0}^4 g_i z^i , \tag{14}
\]
\[
 \begin{split}
 (a_i)&=(-264,456,-217,-5,-595,8325,-30260,40500,-18000),\\
 (t_i)&=(-88,108,-33,0,0,-460,3920,-9000,6000),\\
 (g_i)&=(-8,128,-528,800,-400).
 \end{split}
\]
令 \(H_0=0\)，\(H_n=\sum_{j=1}^n 1/j\)（\(n\ge1\)），并定义
\[
 b_\ell=\begin{cases}1/\ell&\ell>0,\\0&\ell\le0,\end{cases}
 \qquad
 v_\ell=\begin{cases}H_\ell/\ell&\ell>0,\\\zeta_2&\ell=0,\\0&\ell<0.\end{cases}
\]
因为 \([z^\ell]V_z=H_\ell/\ell\) 对 \(\ell>0\) 成立，所需的闭式为
\[
 \boxed{\begin{aligned}
 P_n&=-\frac1{45}\sum_{i=0}^{\min(8,n+4)}a_i
       +\frac1{15}\sum_{i=0}^8 t_i b_{n+5-i}+\sum_{i=0}^4 g_i v_{n-i},\\
 S_n&=\frac1{12}\left(\frac3{2n+5}-\frac1{2n+7}\right)
      -\frac1{30}\left(\frac6{n+3}-\frac6{n+4}+\frac{11}{n+5}\right).
 \end{aligned}} \tag{15}
\]
特别地，\(P_{-1}=1/2,\ S_{-1}=-7/120\)。已知三阶表在下文与这两列作独立的代数核对。

## 7. 最高对数逐幂非零

先处理 \(m=0\)。将[树级结果式 (3)](https://arxiv.org/pdf/1801.03219#page=1)乘二换成 \(dz\) 谱，直接展开得到
\[
 F_{0,0;n}=H_{n+2}-\frac32+
 \frac{3(n^2+10n+19)}{(n+3)(n+4)(n+5)} .
\]
它在 \(n=-1\) 时为 \(3/4\)，在 \(n\ge0\) 时两项之和严格为正。

下取 \(m\ge1\)。由式 (15)，在 \(n=-1\) 时 \(P_n+mS_n=0\) 要求 \(m=60/7\)。在 \(0\le n\le4\) 时，\(P_n\) 含有非零的 \(g_n\zeta_2\)，其余部分和 \(S_n\) 都是有理数，也不可能抵消。

对 \(n\ge5\)，展开 \(H_{n-i}=H_n-\sum_{j=0}^{i-1}1/(n-j)\)，写成
\[
 P_n=A_n H_n+B_n,\qquad
 A_n=\sum_{i=0}^4\frac{g_i}{n-i}
 =-\frac{8(n^4+6n^3+23n^2+42n+24)}{\prod_{i=0}^4(n-i)}\ne0.
\]
定义整数
\[
 D_n=180(2n+5)(2n+7)\prod_{j=-4}^{5}(n+j),\qquad
 C_n=D_n A_n .
\]
式 (15) 表明 \(D_nB_n,D_n S_n\) 也都是整数。差分中的每项 \(1/[(n-i)(n-j)]\) 满足 \(j<i\)，不需要重复的分母因子。若某个整数 \(m\) 能使 \(P_n+mS_n=0\)，必有
\[
 \operatorname{den}(H_n)\mid C_n , \tag{16}
\]
其中 \(\operatorname{den}\) 取最简正分母。

**有限段。** 对 \(5\le n<2048\)，式 (16) 只留下 \(5,6,7,8,9,10\)。以下是完整的整数与有理数筛选，计算量与待判定的微扰阶数无关。

~~~python
from fractions import Fraction
from math import prod

H = Fraction(0)
candidates = []
for n in range(1, 2048):
    H += Fraction(1, n)
    if n < 5:
        continue
    C = (-1440 * (2*n+5) * (2*n+7) * prod(range(n+1, n+6))
         * (n**4 + 6*n**3 + 23*n**2 + 42*n + 24))
    if C % H.denominator == 0:
        candidates.append(n)
assert candidates == [5, 6, 7, 8, 9, 10]
~~~

对这六项，式 (15) 给出的 \(-P_n/S_n\) 依次为
\[
 \frac{25041}{847},\quad \frac{8721}{262},\quad
 \frac{15838628}{427371},\quad\frac{3389947}{82922},\quad
 \frac{105856925}{2365902},\quad\frac{4675571}{96124}.
\]
均非整数。

**无限段。** 对 \(n\ge2048\)，取 \(N=2\lfloor n/2\rfloor\)，令 \(\Pi\) 为所有 \(N/2<p\le N\) 的素数的乘积。每个这样的素数只整除 \(1,\ldots,n\) 中的一个数 \(p\)，故 \(H_n\) 的最简分母含该素因子。于是 \(\Pi\mid\operatorname{den}(H_n)\)。

用中心二项式系数给出初等下界，
\[
 \frac{2^N}{N+1}\le \binom N{N/2}
 \le N^{\sqrt N}4^{N/3}\Pi .
\]
上界中，\(p\le\sqrt N\) 的各个素数幂至多为 \(N\)，因为阶乘估值之差在每个 \(p^j\le N\) 上至多贡献 1。大于 \(\sqrt N\) 的素数至多贡献一次，其中 \(N/3<p\le N/2\) 不贡献。其余小于等于 \(N/3\) 的素数用 \(\prod_{p\le x}p\le4^x\)。后一个不等式可按整数归纳，在 \(2r\) 处用 \(\binom{2r}{r}\le4^r\) 控制 \((r,2r]\)，在 \(2r+1\) 处用 \(\binom{2r+1}{r}\le4^r\) 控制 \((r+1,2r+1]\)。

另一方面，\(\sum_i |g_i|=1864\)。在 \(D_n g_i/(n-i)\) 中消掉一个线性因子，再用 \(2n+7\le2(n+5)\)，得到
\[
 |C_n|\le 180\cdot4\cdot1864\,(n+5)^{11}
 \le 1350000\,(N+6)^{11}.
\]
因此只需比较
\[
 \log\Pi\ge \tfrac13N\log2-\log(N+1)-\sqrt N\log N,\qquad
 \log|C_n|\le \log1350000+11\log(N+6).
\]
在 \(N=2048\) 时左下界大于 \(120.5\)，右上界小于 \(98.1\)。两界之差的导数为
\[
 \frac{\log2}{3}-\frac1{N+1}
 -\frac{\log N+2}{2\sqrt N}-\frac{11}{N+6},
\]
在 2048 处已经为正，此后各减项单调下降。故 \(\Pi>|C_n|>0\)，与式 (16) 矛盾。结合有限段，这证明了所有 \(m,n\) 的非零性。

## 8. N³LO 的两列预测

式 (13) 还能用已知的 NLO、NNLO 结果确定 N³LO 的次高对数。由式 (10)，
\[
 F^{\rm SS}_{1,0}=dE_s(0,z),\qquad
 F^{\rm SS}_{2,1}=2d^2[E_s(0,z)+\partial_\nu D_s(0,z)] .
\]
因此
\[
 \boxed{\begin{aligned}
 F_{3,3}&=d^2(P+3S)=2d F_{2,2}-d^2 F_{1,1},\\
 F_{3,2}&=\frac{3d}{2}(F_{2,1}+F^{\rm SS}_{2,1})-3d^2 F^{\rm SS}_{1,0}.
 \end{aligned}} \tag{17}
\]
第二行也给出任意幂次的系数算法。由旧版 v20 的[三阶精确表副本](../evidence/v20ffcol.json)，按 \(n=-1,0,1\) 的顺序，三阶输入为
\[
 (F_{2,1;n})=\left(
 -\frac{8867}{2700},\quad
 -\frac{8572073}{198450}-\frac{104\pi^2}{27}+64\zeta_3,\quad
 \frac{1563018227}{1786050}+\frac{320\pi^2}{9}-1024\zeta_3\right).
\]
将式 (9) 在 \(\nu=0\) 展开到一次得到其余两项，
\[
 \begin{split}
 (F^{\rm SS}_{1,0;n})&=\left(\frac{14}{225},\frac{13211}{441000},
 \frac{406201}{23814000}\right),\\
 (F^{\rm SS}_{2,1;n})&=\left(\frac{1183}{2700},\frac{101833}{330750},
 \frac{2076709}{8930250}\right).
 \end{split}
\]
相应的 \(a^4 C_F f^3\) 预测为

| \(n\) | \(F_{3,3;n}\) | \(F_{3,2;n}\) |
|---:|---:|---:|
| \(-1\) | \(13/90\) | \(-659/225\) |
| \(0\) | \(85847/14175-16\pi^2/27\) | \(-42594499/992250-104\pi^2/27+64\zeta_3\) |
| \(1\) | \(-440999/4725+256\pi^2/27\) | \(5211309829/5953500+320\pi^2/9-1024\zeta_3\) |

数值约为 \((0.14444444,-2.92888889)\)、\((0.20757129,-4.01179687)\)、\((0.24534967,-4.65151304)\)。式 (17) 的两列都来自泡链的解析结构。第二列还用到了三阶有限谱的输入。下面另以共线因子化核对 \(n=-1\)，目前没有对 \(n=0,1\) 的完整四阶振幅作独立积分。

**任意阶的次高一列。** 固定 \(n\)，省略这个下标。由式 (13) 消去同一个 \(\partial_\nu C(0)\)，当 \(m\ge2\) 时
\[
 F_{m,m-1}=\frac m2d^{m-2}\left\{F_{2,1}+
 (m-2)\left[F^{\rm SS}_{2,1}-2d F^{\rm SS}_{1,0}\right]\right\}.
 \tag{18}
\]
因此一旦有 SS 的两项和 \(F_{2,1}\)，无需为每个 \(m\) 重新积分。

[系数脚本](../src/flavour.py)直接展开式 (9)。记 \(s=z(1-h^2),\ K_*=2/(1+\sqrt{1-s})\)，由 \(K_*=1+sK_*^2/4\) 得
\[
 [s^i]K_*^j=\frac{j}{2i+j}\binom{2i+j}{i}4^{-i},\qquad
 [s^i]K_*^j\log\frac{1+R}{2}=-\partial_j[s^i]K_*^j.
\]
剩下的 \(h^{2p}(1-h^2)^M\) 积分为 \(\mathrm B(p+\tfrac12,M+1)/2\)。插入 \(\log(1-h^2)-2\log2\) 时再乘
\(H_M-2H_{2(p+M+1)}+H_{p+M+1}\)。这把 SS 三列都化成了有理运算。[精确系数表](../results/highest_flavour.json)对 \(n=-1,\ldots,320\) 的每一行验证了式 (11) 和三阶最高对数，另存四阶两列。有限的 322 行用于核验与取值，全 \(n\) 的非零性来自第 7 小节。

## 9. 从共线演化独立核对领先幂

[Dixon、Moult、Zhu 式 (6)、(10)、(12)](https://arxiv.org/pdf/1905.01310#page=3)给出小角领先幂的硬函数和喷注函数演化。暂用该文的 \(\alpha_s/(4\pi)\) 和 \(T_F=1/2\)。设 \(r\ge1\) 为喷注函数的微扰阶数，按下式定义累积分布的前两项，
\[
 \begin{split}
 [C_F n_f^{r-1}]J_q^{(r)}&=q_r L^r+\bar q_r L^{r-1}+\cdots,\\
 [n_f^r]J_g^{(r)}&=g_r L^r+\bar g_r L^{r-1}+\cdots .
 \end{split}
\]
本节 \(g_r\) 表示胶子喷注系数。由[式 (17)–(21)](https://arxiv.org/pdf/1905.01310#page=4)，
\((q_1,\bar q_1,g_1,\bar g_1)=(3,-37/3,1/5,-14/25)\)。
用[附录 A 的时间样矩 (A6)、(A7)](https://arxiv.org/pdf/1905.01310#page=13)和[对数矩 (A11)](https://arxiv.org/pdf/1905.01310#page=14)，对 \(r\ge2\) 得
\[
 \begin{aligned}
 r g_r&=d r g_{r-1},\\
 (r-1)\bar g_r&=dr\bar g_{r-1}-\frac4{25}\delta_{r2},\\
 r q_r&=d(r-1)q_{r-1}-\frac76g_{r-1},\\
 (r-1)\bar q_r&=d(r-1)\bar q_{r-1}-\frac76\bar g_{r-1}
 +\frac{49}{36}(r-1)g_{r-1}-\frac{5453}{1800}\delta_{r2}.
 \end{aligned}
\]
这里的 \(d=2/3\) 来自一圈跑动的味数项。胶子方程另有 \(\gamma_{gg}^{(0)}\) 的同值贡献，两者合成 \(dr\)。夸克方程中乘 \(g_{r-1}\) 的 \(49/36\) 来自 \(L+2\log y\) 的一阶展开，即 \(2\dot\gamma^{(0)}_{gq}/C_F\)。两圈矩 \(\gamma^{(1)}_{qg},\gamma^{(1)}_{qq}\) 在此味数幂只能乘树级夸克喷注，故只在第二阶出现。

解得 \(g_r=d^{r-1}/5\)，\(\bar g_r=-(34r/75)d^{r-2}\)（\(r\ge2\)），
\(\bar q_2=-18587/1800\)，且对 \(m\ge2\)，
\[
 \bar q_{m+1}=d\bar q_m+\frac{959}{1350}d^{m-2}.
\]
对累积量求 \(L\) 导数，再乘树级夸克硬矩 \(1/2\) 和一圈胶子硬矩 \(-71C_F/48\)。由于
\(a^{m+1} f^m=2[\alpha_s/(4\pi)]^{m+1}n_f^m\)，还需整体除以二。回到本文约定，得到
\[
 \boxed{\begin{aligned}
 F_{m,m;-1}&=\frac{(m+1)q_{m+1}}4
       =d^{m-1}\frac{60-7m}{120},\\
 F_{m,m-1;-1}&=\frac{m\bar q_{m+1}}4-\frac{71}{96}m g_m
       =m d^{m-2}\frac{959m-10785}{5400},\qquad m\ge1 .
 \end{aligned}}
\]
在 \(m=1,2,3\) 时，两列依次为
\((53/120,-4913/1800)\)、\((23/90,-8867/2700)\)、\((13/90,-659/225)\)。前两阶可与已知固定阶结果比较，第三阶与式 (17) 逐项一致。共线演化只负责这一行的核对。任意 \(n\) 的结论来自式 (4) 的完整角测量和式 (12) 的解析结构。
