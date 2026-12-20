# 四夸克离壳夸克泡的裸 RV 与 ε 展开

## 1. 计算对象与独立结果

采用 [统一约定](conventions.md)，只取电磁矢量流、\(0<z<1\)、\(\mu^2=Q^2=1\)、\(a=\alpha_s/(2\pi)\)、\(D=4-2\epsilon\)、\(h=1-\epsilon\)、\(f=T_F n_f\)。对四体实虚干涉，保留接在树电流内部胶子上的真空极化夸克圈。使用与 Born 相除的 CDR，未加耦合反项。设 \(X=C_F(C_A-2C_F)\)，本页结果为
\[
 a^2[C_F f\, T_D+X T_X]+a^3[C_F f^2\,V_D+X f\,V_X].
\]
下标 \(D\) 表示直接项。\(V_D\) 覆盖非 singlet 最高味数的裸 RV。\(V_X\) 仅包括同味交换树两边的夸克泡，向 \(C_F^2 f,C_F C_A f\) 分别加 \(-2V_X,V_X\)，其余一圈图应另算。RR、VV 和端点分布均不在这里。

[裸量九点表](../results/v4f_bare.csv) 给出 \(T_D\) 从 \(\epsilon^{-1}\) 到 \(\epsilon^1\)、\(V_D\) 从 \(\epsilon^{-2}\) 到 \(\epsilon^0\)、\(T_X\) 从 \(\epsilon^0\) 到 \(\epsilon^1\)、\(V_X\) 从 \(\epsilon^{-1}\) 到 \(\epsilon^0\) 的系数。以半角为例，
\[
\begin{aligned}
 T_D&\simeq-2.425720296/\epsilon-26.95455397-165.94236\,\epsilon,\\
 V_D&\simeq 1.617146864/\epsilon^2+28.02391240/\epsilon+266.72814,\\
 T_X&\simeq-0.37439634-3.5436332\,\epsilon,\\
 V_X&\simeq 0.49919512/\epsilon+7.5586221.
\end{aligned}
\]
[三档求积](../results/v4f_bare.json) 保存每类探测器的各个系数。[闭式表](../results/v4f_pp_hpl.json) 则给出双初级探测器 PP 的裸量，无需相空间求积。双次级 SS 的 [Hermite 系数](../results/v4f_ss.json) 在第 8 节给出权重三 GPL 解。混合 PS 和交换项则给出消去方位角、局部减除后的有限三重积分，尚未全部化为多对数。

## 2. 维数依赖与色因子

沿用 [直接项](bubbles.md) 与 [交换干涉](exch.md) 的外腿标号 \(1_q,2_{\bar q},3_Q,4_{\bar Q}\) 和电流 \(J_{12},J_{14}\)。直接项含 \(|J_{12}|^2\)，交换项使用 \(\operatorname{Re}J_{12}J_{14}^*\) 锚定一个排列。完整测量对交换两反夸克以及电荷共轭对称，故四个交叉项的倍数抵消 \(1/(2!2!)\)。交换负号与两倍实部把色系数 \(C_F(C_F-C_A/2)\) 变成 \(X\)。两个核均以光子投影 \(-g_{\mu\nu}\) 收缩后除 16，再带 Born 自旋因子 \(1/h\)。

[迹计算](../src/v4f_trace.py) 递归用 Clifford 反对易关系移走一对重复 Lorentz 指标。对 \(P_i=\gamma\cdot a_i\)，
\[
 \gamma^\mu P_1\ldots P_n\gamma_\mu=(-1)^n D P_1\ldots P_n
 +2\sum_{j=1}^n(-1)^{n-j}P_jP_1\ldots\widehat P_j\ldots P_n .
\]
直接项先缩并次级迹，交换项用单条缝合迹。未对运动学取四维 Gram 关系。逐分母与 [另一套树图引擎](../src/v4b_tree.py) 比较全部 \(D\) 次数，直接 3 组及交换 4 组完全相等。该比较在因子 \(1/h\) 之前作，后一引擎交换项须乘 \(-1/2\)。

取 \(s=s_{34}\) 或 \(s_{23}\)，每个胶子振幅的裸实部乘子剥去 \(af\) 为
\[
 -\frac{b}{\epsilon}K(\epsilon)s^{-\epsilon},\quad
 b=\frac23,\quad
 K=6e^{\gamma_E\epsilon}\Gamma(1+\epsilon)B(2-\epsilon,2-\epsilon)\cos(\pi\epsilon)
 =1+\frac53\epsilon+
 \left(\frac{28}9-\frac72\zeta_2\right)\epsilon^2+\ldots .
\]
这是费曼参数 \(x(1-x)\) 的横向投影积分；相位从 \((-s-i0)^{-\epsilon}\) 取实部得到。直接两边的 \(s\) 都是 \(s_{34}\)，交换两边为 \(s_{34},s_{23}\)。避免误把 \(K\) 的二阶系数按欧氏值代入。

设测量对能量分数 \(x,y\)，\(g=zxy,\ m=1-x-y+g,\ \tau=1-z\)。无序对包含两个方向。把固定 Born 分母 4 对应的迹除以 \(h\) 后，积分密度为
\[
 \frac{(xy)^2}{2}dx\,dy\ P(\epsilon)
 \left[z\tau(xy)^2m\right]^{-\epsilon}
 \frac{[\lambda(1-\lambda)]^{-\epsilon}d\lambda}{B(h,h)}
 \frac{(\sin\phi)^{-2\epsilon}d\phi}{B(\tfrac12,h-\tfrac12)},\qquad
 P=\frac{e^{2\gamma_E\epsilon}}{\Gamma(2h)} .
\]
\(0<x<1,\ 0<y<(1-x)/(1-zx)\)，\(\lambda=(1-\cos\theta)/2\) 是其余两体静系的极角参数，\(0<\phi<\pi\)。式子由四体归一化 \([e^{\gamma_E\epsilon}\Gamma(h)/\Gamma(2h)]^2\) 与第一台探测器相对角密度 \([z\tau]^{-\epsilon}/B(h,h)\) 相乘得到。\(P/B(h,h)=1-\zeta_2\epsilon^2+\ldots\)，归一化方位角密度一阶插入是 \(-2\ln(2\sin\phi)\)。

## 3. 直接项的局部减除

令 \(A=1-x_1,\ B=1-x_2,\ u=s_{34},\ S=s_{12}=1-A-B+u,\ X_r=s_{13}-s_{14},\ Y_r=s_{23}-s_{24}\)，本节 \(B\) 为传播子变量。设
\[
 H=(AB-u)(A^{-2}+B^{-2}),\qquad
 F_\epsilon=hH+\frac{2(1+u)S-2\epsilon(AB-u)}{AB}.
\]
未作衰变角平均的直接核为 \(Z_\epsilon/u\)。由两条迹得出
\[
\begin{aligned}
 Z_0&=\frac12\left[H+\frac{2(2+u)S+X_r^2+Y_r^2}{AB}
 -\frac1u\left(\frac{X_r}B-\frac{Y_r}A\right)^2\right],\\
 Z_1&=-H-1-\frac{u(S-1)+X_rY_r}{AB},\qquad
 Z_\epsilon=Z_0+\epsilon Z_1+O(\epsilon^2).
\end{aligned}
\]
这里已除 \(h\)。双初级 PP 对衰变完全包容，可用全阶 \(\langle Z_\epsilon\rangle=2hF_\epsilon/(2h+1)\)。混合 PS 和双次级 SS 保留自旋关联。二阶项只在共线面的留数中用到，下面给出留数的全阶表达。

定义 \(I_k\) 为四体直接测量再插入 \(u^{-(k-1)\epsilon}\)，\(k=1,2\)。于是 \(T_D=I_1,\ V_D=-2bK I_2/\epsilon\)。固定 \(x=t,\ L=1-zt,\ A=1-t,\ U=Azt/L,\ V=t-U,\ y=Ar/L,\ J=t^2 A^2/(2L^3)\)，记 \(D_0=z\tau(tA/L)^2\)。本段 \(A=1-t\) 用于坐标，只有 PP 和 PS 恰为传播子 \(1-x_1\)。

### PP

令 \(\lambda=1-r\)，\(u=A\lambda\)，
\[
 I_{k,PP}=\int dt\,J\!\int_0^1d\lambda\,\lambda^{-1-k\epsilon}T(\lambda),\quad
 T=r^2 P (D_0 r^2 A^k)^{-\epsilon}
 \frac{2h}{2h+1}F_\epsilon(A,V+A\lambda/L,Ur,A\lambda).
\]
\(F_\epsilon\) 参数次序为 \(A,B,S,u\)。留数取 \(r=1\)。第 5 节把这一项进一步化闭式。

### PS

\(m=A(1-r),\ u=Ar\lambda,\ B=U(1-\lambda)+(V+y)\lambda-2\sqrt{UV(1-r)\lambda(1-\lambda)}\cos\phi\)，此处 \(X_r=2Ur+u-B,\ Y_r=A[r(2-\lambda)-1]\)。
\[
 I_{k,PS}=4\int dt\,dr\, Jr\int_0^1d\lambda\,\lambda^{-1-k\epsilon} T(\lambda),\quad
 T=\frac{P}{B(h,h)}
 [D_0r^2m(1-\lambda)(Ar)^{k-1}]^{-\epsilon}
 \langle Z_\epsilon\rangle_{\phi,\epsilon}.
\]
共线时 \(\langle Z_\epsilon\rangle_{\phi,\epsilon}\to [1-2r(1-r)/h]F_\epsilon(A,U,V,0)\)。这可由 \(D\) 维投影 \(\langle\cos^2\phi\rangle=1/(2h)\) 或共线劈裂张量得到。特别地，\(4\int_0^1dr\,r[1-2r(1-r)]=4/3\)，计两条初级腿。此处的全阶 \(h\) 必须保留。

两种配对应用同一式子，记 \([T]_j\) 为 \(\epsilon^j\) 系数、\(\Delta T=T(\lambda)-T(0)\)。
\[
 \int_0^1 d\lambda\,\lambda^{-1-k\epsilon}T(\lambda)
 =-\frac{T(0)}{k\epsilon}+
 \int_0^1\frac{d\lambda}{\lambda}
 \left([\Delta T]_0+\epsilon\{[\Delta T]_1-k\ln\lambda[\Delta T]_0\}\right)
 +O(\epsilon^2).
\]
先从负 \(\epsilon\) 解析延拓。首项保留 \(T(0)\) 至二阶，减除后的角积分只需 \(Z_1\)。共线外的端点由固定非退化角度与 \(xy\) 能量权重控制；余下的对数插入不改变已减去单共线极点后的幂次可积性。

### SS

此时 \(u=Ur,\ m=S=(1-t)(1-r),\ K_s=t+y,\ d=t-y,\ v^2=K_s^2-4u\)。恢复物理传播子 \(B=(K_s-v(1-2\lambda))/2,\ A=K_s-B\)，\(X_r+Y_r=d\)。条件均值与方差为
\[
 \overline X_r=\frac{d[u(K_s-2)+(K_s-2u)B]}{v^2},\qquad
 \operatorname{var} X_r=\frac{2Su}{h}(1-d^2/v^2)\lambda(1-\lambda).
\]
由反冲静系的等方横向投影得到，方差中的 \(1/h\) 在一阶也有贡献。将 \(Z_\epsilon\) 内的二次项按此平均，
\[
 I_{k,SS}=\int dt\,dr\,d\lambda\ J r\,\frac{1-t}{U}
 \frac{P}{B(h,h)}
 [D_0r^2 m\lambda(1-\lambda)u^{k-1}]^{-\epsilon}
 \langle Z_\epsilon\rangle_{\phi,\epsilon}.
\]
\(u\) 已由测量固定，此支无维数极点。数值实现见 [v4f_direct.cpp](../src/v4f_direct.cpp)。

## 4. 交换项与方位角对数

采用 [交换干涉第 3 节](exch.md) 的四行置换及内胶子虚度积 \(H_j\)。\(t_X^{(0)},t_X^{(1)}\) 表示固定自旋分母 4 的迹前两项，\(d\Pi_4^{(0)}\) 含四维配对测量与重数，则
\[
\begin{aligned}
 T_X^{(0)}&=\int d\Pi_4^{(0)}\,t_X^{(0)},\\
 T_X^{(1)}&=\int d\Pi_4^{(0)}\left[
 t_X^{(1)}+t_X^{(0)}(1-\ln[z\tau(xy)^2m\lambda(1-\lambda)]-2\ln(2\sin\phi))
 \right],\\
 V_X&=-\frac{2b}{\epsilon}T_X^{(0)}
 + b\int d\Pi_4^{(0)} t_X^{(0)}(\ln H_j-10/3)-2bT_X^{(1)}+O(\epsilon).
\end{aligned}
\]
常数 1 来自 \(1/h\)。第 24 行将 \(\ln H_j\) 换成 \(2\ln s_{34}\) 仅在测量积分之后成立。交换项单共线至多为逆平方根，三共线硬极限在开区间无支撑，故此处可逐项取导。

对角分母 \(a+b_\phi\cos\phi\)，定义 \(\delta=\sqrt{a^2-b_\phi^2},\ w=-b_\phi/(a+\delta)\)。常数阶余弦矩为 \(w^n/\delta\)。由于 \(-2\ln(2\sin\phi)=2\sum_{j\ge1}\cos(2j\phi)/j\)，一阶方位角插入对应
\[
 \frac{U_n}{\delta},\quad U_n=\sum_{j\ge1}\frac{w^{|2j-n|}+w^{2j+n}}j .
\]
在 \(\lfloor n/2\rfloor\) 处分段即为有限多项式和 \(-\ln(1-w^2)\)。二次分母对 \(a\) 取负导数，得到 \((aU_n+\delta wU_n')/\delta^3\)。PS 仅需 \(n=0\) 和二次多项式。交换项分子关于角变量至多四次，五个离散余弦节点即足够。第 24 行在 \(Y=0\) 有表观极点，先把两阶分子各自写成 \(N(0)+Y\widetilde N(Y)\)。[生成代码](../src/v4f_poly.hpp) 已将 \(N(0)\) 中的 \(Br-gm\) 完整提出，在 \(1/Y\) 平均中抵消 \(|\lambda-Z|\)，剩下符号及可积对数，在 \(Z=gm/(AB)\) 左右分开求积。实现见 [v4f_exchange.cpp](../src/v4f_exchange.cpp)，本段的 \(A,B,r,Y\) 沿用交换干涉坐标。

## 5. PP 裸项的全角解析解

### 5.1 从两重积分到 Gauss 矩

定义
\[
 \alpha=4-2\epsilon,\quad \rho=2+k,\quad \gamma=4-\rho\epsilon,\qquad
 J_k=-k\epsilon I_{k,PP}.
\]
在原来的 \(x,y\) 域改用 \(l=(1-y)/(1-zy),\ x=lq\)，则 \(A=1-lq,\ B=\tau l/(1-zl),\ m=B(1-q)\)。把 \(q\) 按 \(q^{\alpha-1}(1-q)^{-1-k\epsilon}/B(\alpha,-k\epsilon)\) 平均，定义
\[
 F(l)={}_2F_1(1,\alpha;\gamma;l)
 =\left\langle\frac1{1-lq}\right\rangle,\quad
 F_2=F+lF',\quad l(1-l)F'=(1-\gamma+\alpha l)F+\gamma-1 .
\]
首个恒等式来自 Euler 表示，最后一个由幂级数系数的比值得到。故
\[
 J_k=\mathcal N_k\int_0^1 dl\,\frac{l^{\gamma-1}(1-l)^{\alpha-1}}{(1-zl)^\gamma}
 \left\{\frac{h(1-zl)^2}{\tau l^2}+\frac{2z}{l}
 +h\tau F_2
 +2\left[\frac{z^2/\tau-\epsilon}{l}+z(1+\epsilon)-z^2/\tau\right]F\right\},
\]
\[
 \mathcal N_k=(z\tau)^{-\epsilon}\tau^{-k\epsilon}
 \frac{e^{2\gamma_E\epsilon}}{\Gamma(2h)}\frac{h}{2h+1}
 \frac{\Gamma(\alpha)\Gamma(1-k\epsilon)}{\Gamma(\gamma)}.
\]
这一式子可直接由 \(AB-m=\tau xy,\ S=zxy\) 导出。

定义不含 \(z\) 的矩 \(M_a=\int_0^1 l^{a-1}(1-l)^{\alpha-2}F(l)dl\)。分部积分 \(F'\) 的一阶式得
\[
 (a-1) M_{a+1}=(a+1-\gamma)M_a+(\gamma-1)B(a,\alpha-1).
\]
\(a=\gamma-1\) 右端第一项为零，故 \(M_\gamma=C=(\gamma-1)B(\gamma-1,\alpha-1)/(\gamma-2)\)。令
\[
 R(z)=\sum_{n\ge0}\frac{(\gamma-1)_n}{n!}z^n M_{\gamma+n}
 =\frac C\tau\,{}_2F_1(\gamma-2,\gamma-1;\gamma+\alpha-2;z).
\]
等号可代入递推逐幂验证。把 \(M_{\gamma+j}\) 的被积函数再乘 \((1-zl)^{-\gamma}\) 后记为 \(\mathcal M_j\)。级数微分、积分即得
\[
 \mathcal M_1=R'/(\gamma-1),\qquad
 \mathcal M_0=R+z\mathcal M_1,\qquad
 \mathcal M_{-1}=M_{\gamma-1}+z(\mathcal M_0+R)+(\gamma-2)\int_0^zR(u)du .
\]
不含 \(F\) 的项直接用 \(\mathcal B(a,d)=B(a,d)\,{}_2F_1(\gamma,a;a+d;z)\)。例如 \(F_2\) 的贡献去掉 \(h\tau\) 为
\((2-\gamma)\mathcal M_0+(\alpha-1)\mathcal M_1+(\gamma-1)\mathcal B(\gamma,\alpha-1)\)。独立实现 [v4f_pp.py](../src/v4f_pp.py) 使用 Gauss 函数和 \(R\) 的正半径级数积分。

### 5.2 独立边界常数

变换 \(F=(1-l)^{-1-k\epsilon} {}_2F_1(\gamma-1,-k\epsilon;\gamma;l)\) 并按 Euler 权重积分，
\[
 M_{\gamma-1}=B(\gamma-1,\gamma-2)\,
 {}_3F_2\left(\begin{matrix}\gamma-1,\gamma-1,-k\epsilon\\\gamma,2\gamma-3\end{matrix};1\right).
\]
令 \(R_n=36/[n(n+3)^2(n+4)]\)，\(H_n\) 为调和数，\(L_n=-3+1/n+1/(n+1)+1/(n+2)+3/(n+3)+2/(n+4)\)。展开 Pochhammer 符号，超几何因子为
\[
 1-k\epsilon\{r_0+\epsilon(2r_1+\rho r_2)\}+O(\epsilon^3),\qquad
 (r_0,r_1,r_2)=\sum_{n\ge1}R_n(1,H_{n-1},L_n).
\]
部分分式求和得到
\[
 r_0=\frac{245}{12}-12\zeta_2,\qquad
 r_1=\frac{815}{16}-22\zeta_2-12\zeta_3,\qquad
 r_2=-\frac{1175}{48}+41\zeta_2-36\zeta_3 .
\]
如 \(R_n=1/n+8/(n+3)-12/(n+3)^2-9/(n+4)\)，用
\(\sum H_{n-1}(1/n-1/(n+j))=\sum_{l=1}^j H_l/l\)
和 \(\sum H_{n-1}/n^2=\zeta_3\)，移位平方分母时逐次减去
\(\sum_{n\ge1}1/[n(n+l)^2]=H_l/l^2-(\zeta_2-H_l^{(2)})/l\)。
未使用旧角分布拟合边界。

### 5.3 两主积分与 HPL

令
\[
 I_j^*=\int_0^1 dl\,W(l)(1-zl)^{-j},\quad
 W=l^{-\rho\epsilon}(1-l)^{-2\epsilon}(1-zl)^{\rho\epsilon}.
\]
\(\mathcal B\) 及 \(R\) 全部只需 \(I_{-2}^*,\ldots,I_4^*\)，因为令 \(\xi=1-zl\) 后，\(l^a(1-l)^d/(1-zl)^j=(1-\xi)^a(\xi-\tau)^d/(z^{a+d}\xi^j)\)。对 \(l(1-l)W(1-zl)^{-j}\) 取全导数，
\[
 (j-\rho\epsilon)\tau I_{j+1}^*
 =[(1-j)z+2(j-1)+(2-\rho)\epsilon]I_j^*
 +(2-j-2\epsilon)I_{j-1}^* .
\]
定义 \(V=zI_1^*,\ T=(1-2\epsilon)I_0^*-\rho\epsilon\,\tau V/z\)。对 \(z\) 求导再用递推，
\[
 T'=\frac{\rho^2\epsilon^2}z V,\qquad
 V'=\frac{T}{\tau}+\epsilon\left(\frac{\rho+2}z+\frac{2-\rho}{\tau}\right)V .
\]
\((T,\epsilon V)\) 给出两字母的 \(\epsilon\) 形式。原点 \(V(0)=0,\ T(0)=\Gamma(1-\rho\epsilon)\Gamma(1-2\epsilon)/\Gamma(1-(\rho+2)\epsilon)\)。取 \(H_0' =1/z,\ H_1'=1/\tau,\ H_{iw}'=H_i'H_w\)，
\[
\begin{aligned}
 T&=1+\epsilon^2(\rho^2 H_{01}-2\rho\zeta_2)+O(\epsilon^3),\\
 V&=H_1+\epsilon[(\rho+2)H_{01}+(2-\rho)H_{11}]\\
 &\quad+\epsilon^2[(\rho+2)^2H_{001}+(4-\rho^2)H_{011}
 +4H_{101}+(2-\rho)^2H_{111}-2\rho\zeta_2 H_1]+O(\epsilon^3).
\end{aligned}
\]
最后的 \(\int R\) 只需积分 Laurent 单项式乘 HPL 与 \(H_w/\tau\)。按幂次分部积分，逐项扣去原点 Laurent 常数，负幂及 \(\ln z\) 在总和中消失。生成的 [有理系数表](../results/v4f_pp_hpl.json) 权重最高为三。外键 \(k=1,2\)，每行是
\[
 [\epsilon^j]\,(z\tau)^\epsilon\tau^{k\epsilon}J_k,\quad j=0,1,2.
\]
内键「字串,i,l」乘 \(H_{\rm 字串}(z)\zeta_2^i\zeta_3^l\)，空字为 1。还原指数后 \(T_{D,PP}=-J_1/\epsilon,\ V_{D,PP}=bKJ_2/\epsilon^2\)。[生成与求值](../src/v4f_hpl.py) 的 pp_closed(z) 按九点表的直接项次序返回六个系数。求值只用实对数及 \(\operatorname{Li}_{2,3}(z),\operatorname{Li}_{2,3}(\tau)\)，其中
\[
 H_{011}=\zeta_3+\tfrac12\ln z\ln^2\tau+\ln\tau\operatorname{Li}_2(\tau)-\operatorname{Li}_3(\tau),\qquad
 H_{101}=H_1H_{01}-2H_{011}.
\]

## 6. 独立校验与复现

在开区间，旧结果提供下列恒等式。令 \(A_\epsilon\) 为剥去 \(C_F\) 的三体树。
\[
 \begin{aligned}
 T_D+b A_\epsilon/\epsilon &= B_f+O(\epsilon),\\
 V_D+2b T_D/\epsilon+b^2 A_\epsilon/\epsilon^2 &= C_{ff}+O(\epsilon),\\
 V_X+2b T_X/\epsilon&=C_X+O(\epsilon).
 \end{aligned}
\]
因此 \(V_D\) 两个极点分别为 \(b^2 A_0,\ b^2 A_1-2bB_f\)，\(V_X\) 极点为 \(-2b B_X\)。有限项中与反项相消的 \(T_D^{(1)},T_X^{(1)}\) 不能靠这些关系独立核定。[逐点校验](../results/v4f_checks.json) 特意额外使用独立树振幅作未约化的 \(\phi\) 求积，在三个相点比较 PS、SS、四个交换分支的常数与一阶系数，最大 \(|\Delta|/(1+|\mathrm{ref}|)\) 小于 \(5.7\times10^{-19}\)。PP 闭式在九点与 Gauss 矩求值的最大绝对差低于 \(1.54\times10^{-41}\)，与旧 [PP 重整化结果](ibp_pp.md) 及三体反项合并检验的最大偏差低于 \(9.19\times10^{-41}\)。

[三维求积](../src/v4f_run.py) 用 long double 与分段 Gauss–Legendre。每半区用五次端点映射，直接项每半区 \(24,40,64\) 节点，交换项为 \(24,36,48\)。PS 在 \(U/(U+V+y)\) 分段，交换在 \(Z\) 分段。九点最后一档与旧 \(C_{ff},C_X\) 闭合的最大绝对偏差分别 \(5.50\times10^{-9},3.98\times10^{-7}\) 以内。最后两档的裸有限项最大绝对变化分别 \(1.07\times10^{-6},1.22\times10^{-5}\) 以内。表中保留更多数字供复算与查错，网格变化不可充当严格误差上界。

从项目根目录运行，需项目现有 Python 依赖及 C++17 编译器。

```bash
python src/v4f_trace.py
python src/v4f_hpl.py
python src/v4f_run.py
python src/v4f_verify.py
```

## 7. 五体包容衰变可复用的权重四解

为使用相同离壳母线的三体衰变投影，额外求出 \(k=2\) 的 \(J_2=-2\epsilon I_{2,PP}\) 至 \(\epsilon^3\)。[v4f_weight4.py](../src/v4f_weight4.py) 中 smooth_coefficients(z) 返回 \(J_2\) 的 \((0,1,2,3)\) 阶，不含后续胶子衰变比值，也未除 \(-2\epsilon\)。[新系数表](../results/v4f_weight4.json) 的 rows 键保存乘去 \(\exp[-\epsilon(\ln z+3\ln\tau)]\) 的四项，单项式键扩展为「字串,i,j,k」，依次乘 \(H_w\zeta_2^i\zeta_3^j\zeta_4^k\)。

### 7.1 权重四边界

设 \(H_N(w)=\sum_{N\ge n_1>\cdots>n_d>0}n_1^{-w_1}\ldots n_d^{-w_d}\)，空字等于 1。第 5.2 节的 \(L_n\) 推广为
\[
 L_n^{(p)}=\sum_{(a,j)=(-2,2),(1,3),(2^p,4)}
 a\left[\sum_{i=0}^j(n+i)^{-p}-H_j(p)\right].
\]
在 \({}_3F_2(1)\) 第 \(n>0\) 项提出 \(-k\epsilon R_n\) 后，余下因子的对数一阶为 \(2H_{n-1}(1)+\rho L_n^{(1)}\)，二阶为
\(\tfrac12[(3\rho^2-k^2)H_{n-1}(2)+\rho^2 L_n^{(2)}]\)。故该超几何函数的三阶系数等于
\[
 -\frac{k}{2}\sum_{n\ge1}R_n\left[
 8H_{n-1}(1,1)+(4+3\rho^2-k^2)H_{n-1}(2)
 +4\rho L_n^{(1)}H_{n-1}(1)+\rho^2((L_n^{(1)})^2+L_n^{(2)})\right].
\]
\(R_n=O(n^{-4})\)，所用调和数与其导数仅增长对数幂，可逐项展开。

具体约化对任一 \((n+j)^{-p}H_{n-1}(a,w)\) 先平移到 \(m=n+j\)，将
\(H_{m-1}(a,w)-H_{m-j-1}(a,w)\) 写成 \(\sum_{l=1}^j (m-l)^{-a}H_{m-l-1}(w)\)。于是首项产生 \(\zeta(p,a,w)-H_j(p,a,w)\)，减去的移位只产生深度更低的和，递归做有理部分分式并补回低限。对 \(p=1\) 先用共同上限 \(N\)，程序在每次拆分验证所有单极点系数之和为零，平移上限引起的 \(O(\log^dN/N)\) 消失。所需
\[
 \zeta(2,1)=\zeta_3,\quad\zeta(2,1,1)=\zeta_4,\quad
 \zeta(2,2)=\tfrac34\zeta_4,\quad\zeta(3,1)=\tfrac14\zeta_4
\]
分别由迭代积分反射对偶、\(\zeta_2^2=2\zeta(2,2)+\zeta_4=2\zeta(2,2)+4\zeta(3,1)\) 和 \(\zeta_2^2=5\zeta_4/2\) 得到。最终 \(k=2\) 的边界超几何因子为
\[
 1+\epsilon(24\zeta_2-245/6)+\epsilon^2(-240\zeta_2+336\zeta_3-95/12)
 +\epsilon^3\left(\tfrac{292}3\zeta_2-3392\zeta_3+3360\zeta_4+\tfrac{20161}{72}\right)
 +O(\epsilon^4).
\]

### 7.2 角度演化与独立检验

第 5.3 节两主积分在三阶有
\[
 T_3=-2\rho(\rho+2)\zeta_3+
 \rho^2[(\rho+2)H_{001}+(2-\rho)H_{011}],\quad
 V_3=\mathcal I_1 T_3+
 [(\rho+2)\mathcal I_0+(2-\rho)\mathcal I_1] V_2,
\]
\(\mathcal I_i\) 将字母 \(i\) 前置。按同一递推处理有理权重并还原 \(\mathcal N_2\)，结果最高权重四；HPL 在实区间从原点开始，每一步至多前进到右侧奇点距离的一半，局部 Taylor 递推沿实轴延拓。半角结果为
\[
 J_2(1/2)=0.1579214819497218934
 +1.807782038172517376\,\epsilon
 +10.65333729992474082\,\epsilon^2
 +43.69734649086375256\,\epsilon^3+O(\epsilon^4).
\]
[额外九点交叉检验](../results/v4f_weight4_check.json) 用未展开的 \({}_3F_2(1)\)、Gauss 函数与 \(R\) 的幂级数，取 \(d=10^{-9}\) 和 58 位工作精度，按
\([J_2(2d)-2J_2(d)+2J_2(-d)-J_2(-2d)]/(12d^3)\)
估计三阶系数，参数为 \(\epsilon\)。最大 \(|\Delta|/(1+|\mathrm{ref}|)\) 小于 \(9.67\times10^{-17}\)。中心差分截断为 \(O(d^2)\)，只用于独立检验，解析系数无数值拟合。

```bash
python src/v4f_weight4.py
python src/v4f_weight4_check.py
```

## 8. SS 裸项的权重三 GPL 解

这里只需求 \(T_{D,SS}^{(1)}\)。以 [SS 的重整化解](nlo_ss.md) 记号，\(T_{D,SS}^{(0)}=B_{SS},\ V_{D,SS}^{(-1)}=-4B_{SS}/3,\ V_{D,SS}^{(0)}=C_{SS}-4 T_{D,SS}^{(1)}/3\)。[v4f_ss.py](../src/v4f_ss.py) 的 closed(z) 返回这四个量，次序为 \(T^{(0)},T^{(1)},V^{(-1)},V^{(0)}\)。第 3 节 SS 的三维直接积分始终独立计算 \(V_{D,SS}\)，可供比较。

### 8.1 精确消去极角和能量

测量腿能量为 \(x,y\)。本节改用 \(K=x+y,\ j=|x-y|/K,\ r=\sqrt{1-z+zj^2},\ d=(1-r^2)/4,\ u=dK^2,\ S=1-K+u\)。\(0<K<2/(1+r)\)，\(0<j<1\)。置 \(b_\lambda=(1-r)/2+r\lambda,\ v=b_\lambda(1-b_\lambda),\ \eta=(1-2Kd)/r^2,\ W=2Su(1-j^2/r^2)(v-d)/r^2\)。按第 3 节的条件均值及方差，
\[
 \langle X_rY_r\rangle=K^2 j^2[1/4-(1/4-v)\eta^2]-W,\quad
 \left\langle(X_r/B-Y_r/A)^2\right\rangle=
 [j^2(\eta-1)^2(1/4-v)+W/K^2]/v^2.
\]
这里取四维方位角平均，\(A=K(1-b_\lambda),B=K b_\lambda\)。一阶核要在 \(\langle Z_1\rangle\) 上再加 \(W/(K^2v)-W/(2K^2u v^2)\)，来自方差 \(W/h\) 的导数。

两个待积函数都是 \(1,1/v,1/v^2\) 的线性组合。置
\(w=(1-r)/(1+r),\ L=-\ln w,\ N=\ln(1-w),\ D_*=\operatorname{Li}_2(w)\)。用
\(1/v=1/b_\lambda+1/(1-b_\lambda),\ 1/v^2=1/b_\lambda^2+1/(1-b_\lambda)^2+2/v\)。
对 \((1,1/b_\lambda,1/b_\lambda^2)\) 沿 \(0<\lambda<1\) 积分，普通权和插入 \(-\ln[\lambda(1-\lambda)]\) 分别给
\[
 \left(1,\frac Lr,\frac1d\right),\qquad
 \left(2,\frac{2(\zeta_2+LN-D_*)+L^2/2}{r},\frac L{dr}\right).
\]
第二行中间项可先分别积两个对数，得到 \([\operatorname{Li}_2(1-w)-\operatorname{Li}_2(1-1/w)]/r\)，再用实轴恒等式合并。

定义 \(p_n\) 为 \(K^3\langle Z_0\rangle\) 中 \(K^{n-1}\) 的系数，\(q_n\) 为其一阶对应量，包括方差导数和极角对数。\(2\le n\le6\)。令 \(a=K(1+r)/2\)，\(xy=wa^2/z,\ S=(1-a)(1-wa)\)，相空间其余插入为
\[
 -\ln[z\tau(xy)^2 S]=\ln(z/\tau)+2L-4\ln a-\ln(1-a)-\ln(1-wa).
\]
对 \(na^{n-1}da\) 平均，后三项给 \(4/n+H_n+g_n\)，其中
\[
 g_n=-N+w^{-n}\left(N+\sum_{l=1}^n w^l/l\right).
\]
定义 \(c=\sqrt{1-z},\ \Delta=\sqrt{r^2-c^2},\ q=\sqrt z\)，从而
\[
 T_{D,SS}^{(1)}=\ln(z/\tau)B_{SS}+\frac1q\int_c^1\frac{dr}{\Delta}\,\mathcal R(r),\quad
 \mathcal R=\frac{d\cdot r}{2z^2}
 \sum_{n=2}^6\frac{(2/(1+r))^n}{n}
 [q_n+p_n(2L+4/n+H_n+g_n)] .
\]
前因子中的 \(d r\) 为标量 \(d\) 乘 \(r\)。在 \(w=0\) 应保留 \(g_n\) 整体或使用其收敛级数。

### 8.2 Hermite 降阶及端点

采用七个函数 \(\mathcal W=(D_*,LN,L^2,\zeta_2,N,L,1)\)，有 \(L'=2/(1-r^2),\ N'=1/[r(1+r)],\ D_*'=NL'\)。依次消去重极点，得到精确恒等式
\[
 \frac{\mathcal R}{\Delta}=
 \frac{d}{dr}\left[\Delta\sum_i f_i\mathcal W_i\right]
 +\frac1\Delta\sum_i\mathcal W_i
 \left[a_i+\frac{b_i}{r+1}+\frac{m_i}{r-1}+\frac{d_i}{r}\right].
\]
[有理表](../results/v4f_ss.json) 的键为 D、LN、LL、Q、N、L、1。每行依次给 \(f_i\) 和 \((a_i,b_i,m_i,d_i)\)。所有 \(d_i\) 为零。脚本用 \(\Delta^2 f'+rf\) 逐阶减去各高次极点并代回检查。边界不可先对每一行分开取极限。用 \(N=(r-1)/2-3(r-1)^2/8+O((r-1)^3)\) 得到
\[
 \sum_i f_i\mathcal W_i=F_0+F_1 L+F_2 L^2+F_Q\zeta_2+o(1),\qquad
 (F_0,F_1,F_2,F_Q)=
 \frac1{z^4}\left(\frac{1044z-2077}{360},\frac{289z-1528}{450},
 -\frac{2z+11}{12},-\frac{2z+11}{15}\right).
\]
所有负幂消失。\(m_{1}=z F_1,\ m_{L}=2zF_2\)，这里 \(m_{1}\) 指常数行，在下面的切向基点处恰抵消对数。低端 \(\Delta(c)=0\)。

### 8.3 有限 GPL 公式

用 \(p=r+\Delta,\ P=1+q,\ u_* = P/(P+c),\ s=(P-p)/(2q)\)。反向积分 \(s:0\to u_*\)，记 \(\omega_a=ds/(s-a)\)。则
\[
\begin{aligned}
 dr/\Delta&=\omega_{P/(2q)},\\
 q\,dr/[(r+1)\Delta]&=\omega_{1/q}-\omega_{P/q},\\
 q\,dr/[(r-1)\Delta]&=\omega_0-\omega_1,\\
 dL&=\omega_{P/q}+\omega_{1/q}-\omega_0-\omega_1,\\
 dN&=\omega_{(P+ic)/(2q)}+\omega_{(P-ic)/(2q)}-\omega_{P/q}-\omega_{1/q},\qquad
 dD_*=N\,dL .
\end{aligned}
\]
原点取 \(L=\ell-\ln s+o(1),\ \ell=\ln(P/z),\ N,D_*\to0\)。定义 \(G(a,\ldots;s)\) 为 \(\omega_a\) 前置的 GPL，\(G(0^n;s)=\ln^n s/n!\)。以 \(\mathcal P_a\) 表示字母前置。于是 \(L,N,D_*\) 由上式直接生成，\(L^2,LN\) 按乘积法则或 shuffle 生成。全角解为
\[
\begin{aligned}
 T_{D,SS}^{(1)}={}&\ln(z/\tau)B_{SS}+F_0+F_1\ell+F_2\ell^2+F_Q\zeta_2\\
 &-\frac1q\sum_i\left[
 a_i\mathcal P_{P/(2q)}
 +\frac{b_i}q(\mathcal P_{1/q}-\mathcal P_{P/q})
 +\frac{m_i}q(\mathcal P_0-\mathcal P_1)\right]\mathcal W_i(u_*).
\end{aligned}
\]
GPL 最高权重三。\(0<u_*<1\)，所有非零字母远离积分开区间，复字母成共轭对。数值执行直接沿三角微分系统递推 Taylor 系数，首步含至多二次 \(\ln s\) 多项式，后续每步长度不超过到最近奇点距离的一半。无剩余相空间积分。

[独立对照](../results/v4f_ss_check.json) 的九点中，40 位 GPL 与 33 位直接径向积分最大绝对偏差低于 \(6.0\times10^{-33}\)。与第 3 节原三维 long double 求积的四项最大绝对偏差低于 \(6.29\times10^{-13}\)。两条解析路线共用 CDR 迹。径向对照只检验 Hermite、边界与 GPL 化简。

```bash
python src/v4f_ss.py
python src/v4f_ss_check.py
python tests/v4f_test.py -v
```
