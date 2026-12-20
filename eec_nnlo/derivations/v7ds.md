# D 五体的转折匹配与非有序双对数

沿用 [v6ds](v6ds.md) 的归一化、修过腿次序的 \(E_G\)、标号平均和试验函数 \(f(z)=z(1-z)\phi(z)\)。本页结果用于 \((N_c-1/N_c)N_c n_f\) 天线系数的减除后五体层。转折的缩放函数是**光锥横动量平移前后两个双软核之差**。在先固定真实软角紧区、提取双对数、再撤去软角限制的次序下，\(s_{34}\) 最小的两个硬共线角点给出
\[
 \left[\sqrt\eta\log^2(1/\eta)\right]_{\rm 两角点}^{\rm 取序}
 =-\frac{25\pi^2}{768}\int_0^1\frac{f(z)\,dz}{[z(1-z)]^{3/2}},
 \qquad M_0=-\frac{25\pi^3}{384}.
 \tag{1}
\]
这里采用平方根自旋开关。面积确为上一轮严格有序部分的 \(5/3\) 倍。第 7、8 节进一步证明，在固定 \(u/(E_3+E_4)^2\ge u_0>0\) 时可保留全部真实硬软角，两个角点的系数是 \(5{\cal I}_f(u_0)/48\)。还缺 \(u_0\downarrow0\) 与切截一起取极限的一致性，不能据此宣称整个无角限制五体层有同一系数。

## 1. 坐标与公式

取单位标度下 \(P^2=J^2=0,\ 2P\cdot J=1\)。在 \(P+J\) 静系先造事件再整体归一化及反冲。四动量写作 \(\beta P+\alpha J+k_\perp\)，二维向量用粗体，\(\alpha\beta=|\mathbf k|^2\)。令
\[
 p_1=P,\quad p_2=J,\quad p_5=cP+bJ+\lambda R n_\perp,\quad
 p_i=\lambda q_i\ (i=3,4),\quad R=\sqrt{bc}/\lambda,\quad |\mathbf n|=1 .
\]
在此坐标内 \(b,c\) 是归一化前的边，等于归一化后相应边除以 \(s_{12}\)。可取 \(X=\alpha_3+\alpha_4=1\) 固定径向标度，或如 [v6ds](v6ds.md) 在最后换回 \(E_3+E_4=1\) 的软参考矢量。后者才用于其式 (3) 中的角积分。前者的两粒子测度为 \(\lambda^3 d\lambda\,d\alpha_3\,d^2\mathbf k_3 d^2\mathbf k_4/(\pi^2\alpha_3\alpha_4)\)，直接来自 \(d\alpha\,d^2\mathbf k/(\pi\alpha)\)。从硬三体静系改用本坐标时，硬体边变换的 Jacobian 为 \((1+b+c)^{-3}\)，软体的有限反冲也趋于单位，故角点处两种算法的常数一致。

记 \(u=2q_3\cdot q_4,\ Y=\beta_3+\beta_4,\ m=Y-u/X,\ s_0=q_3+q_4-(u/X)P\)。下文先把 \(\alpha_i,\beta_i,u\) 限在正紧集，**不限制 \(m\)**。定义
\[
 \begin{aligned}
 F(q)&=E_q[f(\alpha/(\alpha+\beta))+f(\beta/(\alpha+\beta))],\\
 G&=(\alpha_3^2+\alpha_4^2)/(u X^2),\\
 V&=\frac{2[uXY-(\alpha_3\beta_4-\alpha_4\beta_3)^2]}{u^2X^2Y^2}
       [F(q_3)+F(q_4)],\\
 H&=\frac{2G}{Xm}F(s_0),\qquad U=V-H .
 \end{aligned}
\]
本页的 \(H\) **包含**测量，\(m=0\) 按连续值。令 \(V^\perp\) 在两软腿绕其总三动量转正九十度后求值，\(U_{\rm s}=(V+V^\perp)/2-H\)。若轴长为零可按零测集处理。

在 \(t=b/\lambda\to0,\ \rho=\lambda/c\to0,\ c\to0\) 中保留
\[
 d(A)=R\,\frac{b}{b+c\lambda A}.
\]
\(T_i\) 在保持 \(\alpha_i\) 不动时把 \(\mathbf k_i\) 换成 \(\mathbf k_i+d(\alpha_i)\mathbf n\)，以无质量条件重算 \(\beta_i\)。对一对输入上的函数 \(L\)，定义 \(\overline T L=(T_3L+T_4L)/2\)。当 \(d(1)\) 有有限正极限，映射后不在共线面上时有
\[
 \boxed{\quad bc\lambda^3{\cal K}_{\rm off}=(U-\overline T U)/4+o(1),
 \qquad bc\lambda^3{\cal K}_{\sqrt{\ }}=(U-\overline T U_{\rm s})/4+o(1).\quad}
 \tag{2}
\]
右端各 \(T_i\) 只作用于紧接的一个函数，旋转发生在平移**之后**。例如 \(c=\lambda^\alpha\) 时，以下三列给出穿过转折的连续参数 \(v>0\)。

|条件|参数选择|\(d(A)\) 的极限|
|---|---|---|
|\(\alpha<1/2\)|\(b=(v^2\lambda^4 c)^{1/3}\)|\(v/A\)|
|交点|\(c=v\sqrt\lambda,\ b=c\lambda\)|\(v/(1+A)\)|
|\(\alpha>1/2\)|\(b=v^2\lambda^2/c\)|\(v\)|

## 2. 逐项推导

[精确程序](../src/v7ds.py) 使用 [固定来源](../src/v5ad_limits.py) 的天线和 303 块 CDR 迹。对 \(s_{12},s_{13},s_{14},s_{15},s_{23},s_{24},s_{25},s_{34},s_{35},s_{45}\) 同时提取 \(t,\rho,c\) 次数。软硬乘积中 \(s_{35},s_{45}=\lambda c(\alpha_i+O(\sqrt{t\rho}))\)。每个树分母的和式都含同时达到三种最低次数的项。三个界和沿 \(t=\rho=c\) 的界分别为 \((-1,-5,-6;-12)\)。交点只有六组分母贡献，交叉乘积两侧各 42 项，差为零，给出 \(bc\lambda^4 D_{\rm RR}\) 未测量时的极限 \(B_*/4\)，\(B_*\) 为 \(V\) 中乘测量的系数。界与沿对角线饱和的值一起确定了联合极限。以下逐项结果已包含四种标号平均。

1. **实辐射**。硬 15 的测量 \(O(b)\)，其余硬对相对于背角的偏移贡献 \(O(bc+\lambda^2)\)，故 \(W_5/\lambda\to F(q_3)+F(q_4)\)。实辐射给 \(V/4\)。

2. **先消去 5**。DAK(1,5,4) 的第二输出为 \(S=(1-x)P+(1-y)p_5+(1-z)p_4\)。这里 \(y=s_{54}/(b+s_{54}),\ z=O(t)\)。于是 \(2P\cdot S/\lambda=\alpha_4+O(t)\)，\(\mathbf S_\perp/\lambda=\mathbf k_4+d(\alpha_4)\mathbf n+o(1)\)。当 \(d\to\infty\)，最后一式改为相对误差趋零。因 \(bc A30\to2\)，\(A30 B40\) 的负号单减给 \(-\overline T V/4\)。迭代 \(A30 E30\) 中 \(E30\) 的极限为平移后的 \(G/\lambda^2\)。第二次 DAK 以硬腿开头，两条软腿作另两输入，第二输出除以 \(\lambda\) 后就是平移后的 \(s_0\)。对这样的三体软胶子，\(\lambda T W_3\to 2F(s_0)/(Xm)\)。故迭代给 \(+\overline T H/4\)。平方根开关打开时只把本项中的 \(V\) 换成 \((V+V^\perp)/2\)。

3. **先消去次级对**。DAK(5,4,3) 输出 \(g,s\) 满足
\[
 \begin{split}
 &C=s_{2g}=c(1+O(\rho)),\qquad
 \mathbf v=\mathbf g_\perp/\lambda=(1+O(\rho))R\mathbf n+O(\rho),\\
 &e=s_{1g}=\lambda^2|\mathbf v|^2/C,\quad
 \mathbf w=\mathbf s_\perp/\lambda=\mathbf k_3+\mathbf k_4+R\mathbf n-\mathbf v,\qquad
 s_{1s}/\lambda\to X,\quad h=s_{gs}\sim c\lambda X .
 \end{split}
\]
这里 \(\mathbf v\) 与表格中的标量 \(v\) 无关。只要 \(R\) 不趋零就有 \(e/b\to1\)。含 \(1/e\) 的 \(A40\) 次序在 \(m>0\) 给 \(ec\lambda^2 A40\to 4/(Xm)\)，\(G30\) 给 \(G/\lambda^2\)。其单减结果为 \(-H/4\)。相应 D(1) 迭代有 \(ec\,sd30\to2\)，第二映射 DAK(1,g,s) 产生横动量 \(\mathbf k_3+\mathbf k_4+d(X)\mathbf n\)，光锥分量 \(X\)。将此三体输出记为 \(s_D\)，则 D(1) 给 \(+G F(s_D)/(2 X m_D)\)，\(m_D=2J\cdot s_D\)。

4. **四体天线的三体反项**。\(E40i(1)\) 在 \(\rho\) 上按常规计幂会留下危险的 \(t/\rho\)。先算未施加方向关系的留数。写 \(s_{35,45}=\lambda c(z,Z)\)，则 \(\lambda^4 E40i\) 和 \(\lambda^4 B40i\) 在 \(\rho=0\) 有相同值
\[
 -2(\alpha_3 Z-\alpha_4 z)^2/[u^2 X^2(z+Z)^2].
\]
它乘 \(t/\rho\) 后是 \(O(t^2)\)。扣去后余项在 \(bc\lambda^2\) 缩放下是正则函数，取对角线即可得 \(bc\lambda^2 E40i\to2G,\ bc\lambda^2 B40i\to0\)。又 \(bc\lambda^2 E30\,Q30=O(t)\)。所以只有 \(E_A(1)\) 留下。DAK2(1,5,4,3) 的
\[
 1-r_1=b/(b+s_{35}+s_{45}),\qquad r_2=O(\lambda),\qquad y=O(t+c+\lambda).
\]
末输出横动量除以 \(\lambda\) 后为 \((1-r_1)R\mathbf n+(1-r_2)\mathbf k_4+(1-y)\mathbf k_3\)，光锥分量趋 \(X\)。它与 D(1) 的输出相同，故 \(E_A(1)\) 给 \(-G F(s_D)/(2 X m_D)\)。这两项的抵消是式 (2) 只含单腿平移的原因。

5. **其余项与大位移**。三体通式给 \(|T W_3|\lesssim1/x_g\)。\(x_g\) 至少为其相邻的簇质量不变量，若簇含 1,3,4,5 则 \(\gtrsim\lambda\)，含 2,3,4,5 则 \(\gtrsim c\)。当 \(d\gg1\)，上述 D(1) 与 \(E_A(1)\) 输出的横动量 \(\asymp\lambda d(1)\)，且 \(2P\cdot S\lesssim\lambda\)，故有更强的 \(x_g\gtrsim\lambda d(1)^2\)。先消去 5 的单腿平移也满足 \(s_{3S}\asymp\lambda^2 d(1)^2\)。B40 的两个簇分母分别为 \(\asymp\lambda\) 与 \(\asymp\lambda d(1)^2\)，旋转不变。逐项代入给 \(B40\lesssim\lambda^{-4}d(1)^{-4}, W_4\lesssim\lambda d(1)^2\)，且 \(E30\lesssim\lambda^{-2}d(1)^{-2}\)。故所有平移项至少按 \(d(1)^{-2}\) 衰减。对未平移各项，[计幂表](../results/v7ds.json) 给另一次序 \(A40\) 的缩放贡献为 \(O(b/c)\)，C(1) 为 \(O(t)\)，D(2) 为 \(O(b\lambda/c^2)\)。C(2) 离开映射共线为 \(O(t)\)。\(E_A(2), E_G(2)\) 为 \(O(t)\)，因 \(Q30\lesssim 1/c+\lambda/c^3\)。从 2 开始消去 5 的两个项至多 \(O(b\lambda/c^2)\)，此时 \(s_{3S}\asymp c\lambda\)。以上界也适用于 \(0<t\le T\) 的任意固定 \(T\)，常数可依赖 \(T\)，用以接合上一轮的有序锥。

## 3. 交换积分与极限

### 映射到初级线的两个实际共线面

当 \(R\ll1\) 时，不能单独用 \(b/e\simeq1\)。把含极点的一序 \(A40\)、C(2) 和 D(1) 在相应反射序中先组合，剥掉公共 \(G30\)。令 \(q=s_{2s}\)，用实际横坐标 \(\mathbf v,\mathbf w\)，使 \(q/\lambda=|\mathbf w|^2/(s_{1s}/\lambda)\)。对
\[
 N=e c\lambda (q/\lambda)
  [A40 W_4-sd_D(TW_3)_D-sd_C(TW_3)_C]
\]
在 \(|\mathbf v|\le 3\) 有 \(|N|\lesssim|\mathbf v||\mathbf w|\)。说明如下。

- \(s_{1s}/\lambda,C/c\) 在正紧集。把 \(q,e\) 的显式极点提出后，按上表剩余的和分母除去其最高量级都在正紧集。可把两个末次 DAK 的 \(y\) 各自暂当作 \([0,1]\) 内的独立参数。一般 \(y\) 的同一 \(\rho,x,z\) 仍使两个输出无质量。D 中 \(z=O(e/\lambda)\)，第二输出除以 \(\lambda\) 的横坐标为 \((1-z)\mathbf w+(1-y)\mathbf v\)，正光锥分量有下界，另一分量由无质量条件恢复。故 \(\lambda(TW_3)_D\) 对两横坐标有界光滑，避免了直接相减大分量。C 中 \(x-1,z=O(\lambda)\)，胶子动量除以 \(c\) 后的能量有正下界，\(c(TW_3)_C\) 同样有界光滑。这些界包含对两横坐标的混合一阶导数，且不对 \(y\) 求导。
- 在 \(\mathbf v=0\) 上 D 组合精确并腿，在 \(\mathbf w=0\) 上 C 组合精确并腿，均独立于上述任意 \(y\)。[两个反射序的极点恒等式](v6ds.md) 因此给 \(N(0,\mathbf w)=N(\mathbf v,0)=0\)。先用两次微积分基本定理得到乘积界，再代回真实 \(y\)。
- 对 \(|\mathbf v|>3\)，只需 \(O(|\mathbf w|)\)。含 \(q\) 极点的 A、C 组合沿 \(\mathbf w\) 作一次差分即可，\(e/\lambda\) 在有界集且 \(e/c\) 小，D 乘 \(q/\lambda\) 后直接有界为 \(O(|\mathbf w|^2)\)。

故缩放后该组至多
\[
 C_0\frac{R^2\min(1,|\mathbf v|)}{|\mathbf v|^2|\mathbf w|}.
 \tag{3}
\]
由第一次 DAK 的 \(x-1,y,z=O(\rho)\) 及 \(s_{i5}/(c\lambda)=\alpha_i+O(\sqrt{t\rho})\)，在固定 \(X,\alpha_3,\mathbf k_3\) 时，从 \(R\mathbf n,\mathbf k_3+\mathbf k_4\) 到 \(\mathbf v,\mathbf w\) 的微分为单位阵加 \(O(\rho+\sqrt{t\rho})\)。在 \(R\in[r,2r]\)、\(r\le1\) 的壳上，\(db/b\,d\varphi\) 正比于 \(d^2(R\mathbf n)/R^2\)。对固定 \(\mathbf w\)，\(\mathbf v\) 的区域直径 \(O(r)\)，故 \(1/|\mathbf v|\) 面积分至多 \(O(r)\)，再积 \(1/|\mathbf w|\) 有界。小 \(R\) 壳贡献为 \(O(r)\)，不出现额外对数。大 \(R\) 时 \(|\mathbf v|\asymp R\)，仅余可积的 \(1/|\mathbf w|\)。每个倍频壳的角积分界一致。特别地，式 (2) 在 \(R\to0\) 对 A、D 两项按合并的壳积分理解，不能在映射位置改变的单条射线上强行逐项取极限。

### 平移后的次级对共线与开关

当 \(d(1)\) 从零到无穷扫过时，只有有界且离零的位移区间可能使映射后的 \(s_{3S}/\lambda^2\to0\)。记 \(I\) 为 DAK 的另一输出，\(\sigma=s_{3S}\)，取 \(a=s_{IJ}, B=s_{I3}+s_{IS}, C'=s_{J3}+s_{JS}, x=s_{I3}/B,\ y=s_{J3}/C'\)，\(l=(y-x)/\sqrt{\sigma}\)。由 [B40 的直接符号检验](../src/v7ds.py)
\[
 [\sigma B40]_0=(x^2+(1-x)^2)T(a,B,C')
 -2(a+B+C')\left[l^2-\frac{2a x(1-x)}{BC'}\right].
\]
对软尺度除以 \(\lambda\) 后，\(B/\lambda,C'/\lambda,x,1-x\) 在共线邻域均有正下界。沿 \(I,J\) 作 Sudakov 分解给 \(l=2\sqrt{a x(1-x)/(BC')}\cos\psi+O(\sqrt{\sigma}/\lambda^2)\)。绕实际总三动量转九十度在共线极限把 \(\cos\psi\) 换成 \(\pm\sin\psi\)。这也可在次级对静系比较两个轴，硬腿与反向总动量的张角为 \(O(\sqrt{\sigma}/\lambda)\)。故半和消去自旋项。第一项由 \(E30\) 迭代精确抵消，因 \([\sigma E30]_0=x^2+(1-x)^2\) 且共线面上测量相同。以 \(\sqrt{\sigma}/\lambda\) 作 Taylor 展开时，\(W_4/\lambda\) 和 \(\lambda TW_3\) 及约去尺度后的有理余因子均有界光滑。于是联合缩放余项至多 \(O(\lambda/\sqrt{\sigma})\)。

在 \(\lambda^2 u\le b\le T\lambda\) 内，开关的量 \(w'=s_{15}s_{54}/s_{154}^2\asymp bc/\lambda\)。当 \(d\) 留在有界集，\(\sigma/s_{1543}=O(\lambda)\)，除以 \(\sqrt{w'}\) 至多 \(O(\sqrt{\lambda/c})\)，平方根开关最终打开。若采用 \(\max(w',10^{-3}\sqrt{w'})\)，同一极限仍打开。**纯线性**开关则须比较 \(\lambda^2/(bc)\)，后转折对数域中 \(\beta>2-\alpha\) 时最终关闭。这修正了上一轮中可能把带下限的窄开关与纯线性开关等同的说法。

在光锥坐标里，固定 \(\alpha_3,\alpha_4\)，对于 \(T_4\) 有
\[
 u'=\frac{\alpha_3}{\alpha_4}\,|d(\alpha_4)\mathbf n-\mathbf h_0|^2,\qquad
 \mathbf h_0=\frac{\alpha_4}{\alpha_3}\mathbf k_3-\mathbf k_4 .
\]
真实 \(u\) 有正下界，故 \(d_0=|\mathbf h_0|>0\)。有限尺度下也可直接用原本未参加第一次 DAK 的 \(\mathbf k_3\) 作相对斜率坐标，Jacobian 非退化。于是 \(1/\sqrt{u'}\) 局部一致可积。对缩放函数，设 \(d=d(\alpha_4)\)，其上界函数的方位积分为
\[
 \int_0^{2\pi}\frac{d\varphi}{\sqrt{u'}}=
 \frac{4\sqrt{\alpha_4/\alpha_3}}{d+d_0}\,
 {\rm K}\left(\frac{4dd_0}{(d+d_0)^2}\right)
\]
其中 \({\rm K}\) 用参数约定。半径穿过 \(d_0\) 时仅有可积的对数，且 \(d\log d/d\log b\in[1/2,3/2]\)。所以固定宽度的转折区只贡献单对数。关闭自旋的点值式 (2) 不能直接按绝对值积分。

## 4. 提取双对数

在 \(s_{34}\) 最小的角点上，真实软角紧区保证当 \(\lambda/c\) 足够小时，其余边只有 \(b\) 也可能更小。取 \(b\ge \lambda^2u\)，与另一端反射相加。写 \(c=\lambda^\alpha,b=\lambda^\beta\)，考虑 \(0<\alpha<1,\ 1<\beta<2\)。固定常数截区和省去的 \(O(1/|\log\lambda|)\) 边带不改变二次对数面积。令
\[
 \beta_*=\begin{cases}(4+\alpha)/3&\alpha\le1/2,\\
 2-\alpha&\alpha\ge1/2.\end{cases}
\]
- \(1<\beta<\beta_*\) 时 \(d(1)\to\infty\)，式 (2) 只留 \(U/4\)。额外面积为 \(\int_0^1(\beta_*-1)d\alpha=1/3\)。
- \(\beta_*<\beta<2\) 时 \(d(1)\to0\)。若 \(R\gg1\)，A 与 D 首项直接抵消。若 \(R\ll1\)，用式 (3) 对该组求和。两者都只剩 \(-(V^\perp-V)/8\)，面积 \(2/3\)。在此后转折区，固定软对总动量作完整内部角积分，此差严格为零。

更具体地，先在固定 \(u>u_0\) 内排除真实 \(\alpha_i,\beta_i\to0\)，把缩放核对软角、硬相对方位及 \(b,c\) 倍频壳求平均。第三节的界在每壳均为常数，且 \(1/|\mathbf w|\) 和 \(1/\sqrt{u'}\) 有一致小邻域控制。对 \(\alpha,\beta\) 直线边界的任意窄条先用壳界，再令宽度趋零，内部用前述极限。可先将径向变量换为 \(\sqrt{s_{34}}\)，这只产生趋于单位的平滑比例和有界的对数平移。等价地，在 \(\lambda=\sqrt\eta\,l\) 下，\(l\) 在紧区有上界，按 \((1+|\log l|)^2\) 支配，切截边界因归一化趋于原来的 \(l\sqrt u=1\)。提取系数后再放开真实 \(\alpha_i,\beta_i\) 的角限制。此时总软能量固定为 1，\(XY\ge u_0\)，\(F(s_0)/m\) 有界，故可以先得到上述完整内部角抵消。最后按 [v6ds 第 3 节](v6ds.md) 取 \(u_0\downarrow0\)，其中保留方位平均后的收敛顺序。

加上有序面积 \(1/2\)，合计 \(5/6\)。两端、核、平方根对数变量分别给因子 \(2,1/4,1/4\)。非有序新增的系数为 \(-5\pi^2/384\) 乘式 (1) 的角泛函。截至本节只得到了取序去限。第 7、8 节撤去前两个角限制，仍需固定 \(u_0>0\)。也未包括 \(b<\lambda^2u\)、\(c=O(\lambda)\) 和其它硬退化面。

## 5. \(M_0\) 的方位留数和全核验证

对已平移的两软腿 \(p,k\)，记 \(a=\alpha_p,\ A=\alpha_k,\ e=E_p,\ E=E_k,\ L=(e+E)^2-u\)。对反射成对的事件平均，以消去正负九十度旋转的奇部分。转动后的 \(\alpha_p\) 为
\[
 a_\pm=e-\frac{Y-X}{2}\frac{e(e+E)-u/2}{L}
 \ \pm\ \frac{\mathbf k_p\times\mathbf k_k}{\sqrt L}.
\]
这里叉积取二维有向面积。设
\[
 W(q)=[uXY-4((e+E)q-eX)^2][E(2X-q^2/e)-(X-q)^2] .
\]
则镜像平均后的 \(U_{\rm s}\) 化成
\[
 \frac{ W(a)+[W(a_+)+W(a_-)]/2 }{u^2X^2Y^2 E}
 -\frac{4(a^2+A^2)}{uX^2(X+m)} .
\]
令 \(z=e^{i\varphi}\)，将平移方向写成 \(((z+1/z)/2,(z-1/z)/(2i))\)。平方根在上述和中消失，公分母除常数为 \(u^2Y^2 E(X+m)L^4\)。五因子的 Laurent 半宽分别为 \(1,1,1,1,2\)。一般位置下有理函数除以 \(z\) 在原点正则，圆周均值等于所有单位圆内极点的留数和。对阶数 \(n\) 的极点用消去 \((z-z_i)^{-n}\) 后的 \(n-1\) 阶导数除以 \((n-1)!\)。[验证程序](../src/v7ds_check.py) 以 90 位精度重建各因子的根，另用直接三维矢量旋转作 640 点圆周求积。对 \(p=(-1,2,2,3)/17,\ k=(0,-4,-3,5)/60\) 分别取 \(d/d_0=.50,.85,1.15,1.65\)，两种结果最大绝对差 \(3.76\,10^{-35}\) 以下。重根和极点恰在围道上时本求值器不适用。

[数值记录](../results/v7ds_check.json) 对上一轮的有理射线固定 \(v\) 而非 \(\beta\)，在两分支及交点共测 54 个完整核值。交点取 \(v=.1,\lambda=10^{-20}\)，不转与转动的全核依次给 \(-8.86733495105,-.91627392720\)，与式 (2) 误差均小于 \(4\,10^{-10}\)。

还在交点令 \(\mathbf n=\mathbf h_0/d_0,\ v=(1+\alpha_4)d_0(1+\varepsilon)\) 正面穿过共线。下表各列为 \(\varepsilon bc\lambda^3{\cal K}_{\sqrt{\ }}\)，\(\lambda=10^{-20}\)。

| \(\varepsilon\) |原 REAL*16 探针|稳定探针|缩放函数|
|---:|---:|---:|---:|
|\(10^{-3}\)|6.568406|6.567777|6.567777|
|\(10^{-4}\)|6.901186|6.552703|6.552703|
|\(10^{-5}\)|1522.907056|6.551190|6.551192|
|\(-10^{-5}\)|1908.281939|6.550858|6.550856|

失败来自 DAK 先算接近 1 的数再相减，随后被 \(\sigma^{-1}\) 放大。稳定探针以 \(\rho_{\rm DAK}-1=(\rho_{\rm DAK}^2-1)/(\rho_{\rm DAK}+1)\) 直接取分子中的小项，同时在 pmap5to4 和 pmap5to4to3C 的首映射中直接计算 \(1-x\)。只修前者在最小正点仍给约 2008。程序保留未修结果作为复现。这里未更改生产核或已有数值表，不能由这组极端点推断旧积分的偏差。

对 \(s_{34}/(E_3+E_4)^2\ge .03\) 的旧宽软壳，沿用上一轮的受限角积分，双对数系数为 \(-1.28239786145\)。最后一壳 \(10^{-14}<s_{34}<10^{-13}\) 的双对数项由 \(-.00013806\) 变为 \(-.00023010\)，原 [v5 积分](v5radial.md) 为 \(-.00020750\pm.00000320\)。只保留双对数不能估计全部有限切截误差。单对数、硬退化面、真实软角边界和生产实现的精度仍需单独控制。

~~~bash
export PYTHONPATH=build/lib:src OPENBLAS_NUM_THREADS=1
python src/v7ds.py
python src/v7ds_check.py
V7DS_FULL=1 python tests/v7ds_test.py -v
~~~

编译按 [v5ad4](../src/v5ad4.py) 的配置。普通测试不重编全核，重算精确部分和独立方位积分。

## 6. 转折层单对数的一项解析补偿

本节固定阶跃半径和去限顺序。此量随阶跃定义改变，不能作为全部单对数系数使用。把 \(U_{\rm s}\) 乘以一光滑紧支撑窗，先避开共线、轴长零和软端点，得到 \(W\)。窗与其所乘的核**一起平移**。取 \(X=1\)，缩放后的测度记为
\[
 d\mu=\frac{d\alpha_3\,d^2\mathbf k_3\,d^2\mathbf k_4}{\pi^2\alpha_3\alpha_4}.
\]
对 \(i=4\)，令 \(\mathbf h=\mathbf k_4-(\alpha_4/\alpha_3)\mathbf k_3\)，则 \(d_0=|\mathbf h|,\ u=(\alpha_3/\alpha_4)d_0^2\)。\(i=3\) 用交换式。以 \(\langle T_i(d)W\rangle\) 表示位移长度固定为 \(d\) 时的方位均值。精确有
\[
 \begin{split}
 {\cal D}_i[W]&=\int\frac{d\mu}{\sqrt u}
  \int_0^\infty\frac{dd}{d}\left[
  {\bf1}_{d<d_0}\,W-\langle T_i(d)W\rangle\right]\\
 &=-2\log2\int\frac{d\mu}{\sqrt u}\,W .
 \end{split}
 \tag{4}
\]
证明时给 \(dd/d\) 乘 \(d^{2s}\)，\(0<\Re s<1/2\)。第一项直接给 \(d_0^{2s}/(2s)\)。第二项把平移移到 \(1/|\mathbf h|\) 上。除以原来的 \(1/|\mathbf h|\)，得到
\[
 d_0^{2s}\int\frac{d^2\mathbf x}{2\pi}
 |\mathbf x|^{2s-2}|\hat{\mathbf h}-\mathbf x|^{-1}
 =d_0^{2s}\frac{\Gamma(s)\Gamma(1/2-s)}
 {2\Gamma(1-s)\Gamma(1/2+s)} .
\]
最后一步由两个 Schwinger 参数和二维高斯积分得到。相减在 \(s=0\) 正则，留下 \(-2\ln 2\)。原积分小位移端的方位配对余项为 \(O(d^2)\)，大位移端平移后权重 \(O(1/d)\)，故恒等式在 \(s=0\) 对上述窗成立。

接合时把式 (2) 中的 \(\langle T_i W\rangle\) 以 \({\bf1}_{d<d_0}W\) 作阶跃近似，取完整模型减阶跃模型。第一支在固定转折坐标下 \(d\log b=(2/3)d\log d\)，第二支为 \(2d\log d\)。两支的 \(\alpha\) 长度各为 \(1/2\)。两端、核、位移对数及 \(\log(1/\lambda)\) 到 \(\log(1/\eta)\) 给系数
\(2(1/4)[(1/2)(2/3)+(1/2)2](1/2)=1/3\)。
取式 (4) 右边的极限，先令窗在固定真实 \(u/(E_3+E_4)^2>u_0\) 内趋于 1，再令 \(u_0\downarrow0\)。完整内部角平均消去 \(V^\perp-V\)，径向齐次性使 \(X=1\) 的角积分等于 [v6ds 式 (3)](v6ds.md) 的 \({\cal I}_f\)。得到此阶跃定义下的模型差
\[
 [\sqrt\eta\log(1/\eta)]_{\rm 模型补偿}^{\rm 取序}
 =-\frac{2\ln 2}{3}{\cal I}_f,\qquad
 M_0:\ \frac{5\pi^3\ln 2}{12}.
\]
若把 \(d_0\) 换成 \(a d_0\)，式 (4) 的常数增 \(\ln a\)。未随核平移的真实角窗也会给边界项。此结果未包含阶跃本身的单对数、其它面及真实切截的边界补偿。

程序不依赖极小 \(\lambda\) 即可验算常数。第一条独立数值路径对 \(0<r<1\) 用 \(A(r)=2{\rm K}(r^2)/\pi\)，积 \(\int_0^1[(1-A(r))/r-A(r)]\,dr\)，即上式二维势的实方位积分。另一条直接令 \(W=\exp(-|\mathbf h|^2)\)，径向高斯积分后除以原范数，得到
\[
 \int_0^\infty\frac{dd}{d}
 [\,\operatorname{erfc}(d)-e^{-d^2/2}I_0(d^2/2)\,] .
\]
这里 \(I_0\) 是修正 Bessel 函数。两者在 45 位工作精度给 \(-1.3862943611198906188344642429163531\)，与 Gamma 函数导数的值一致。

## 7. 固定宽软角切截时，非有序区域可保留全部真实硬软角

下面把第三节的边界条件放宽一步。取
\[
 \frac{u}{(E_3+E_4)^2}\ge u_0>0,\quad s_{34}=\min s_{ij},\quad
 b\le\delta\lambda,\quad \lambda/c\le \rho_0,\quad c\le c_0 .
\]
这里 \(X=1\)，三个常数可依赖 \(u_0\) 并取充分小的固定值。此区域的双对数系数在**原始真实角域**上等于受限 \({\cal I}_f(u_0)/24\)，已含两个反射角点。也就是说，非有序新增项在这个区域无需把真实硬软角紧区的去限推迟到取系数后。此节不涉及原有的 \(b\gg\lambda\) 锥。以 \(M_0,u_0=.03\) 为例，[v6ds 的受限积分](v6ds.md) 给非有序新增 \(-0.51295914458\)。

### 7.1 原始边与前一映射

总能量上下有界，两个能量各有正下界，\(u,Y\asymp1\)。令 \(\epsilon=\min\alpha_i\)，本节中它是光锥分数。由
\[
 \tilde\alpha_i=\frac{s_{i5}}{\lambda c}
 =\alpha_i-2\rho R\mathbf k_i\cdot\mathbf n+t\rho\beta_i
 \ge \rho u
\]
及 \(t\le\delta\)，有 \(\epsilon\gtrsim\rho,\ \tilde\alpha_i\asymp\alpha_i\)。又 \(s_{2i}\ge s_{34}\) 给 \(\beta_i\gtrsim\lambda\)。真实边 \(s_{2i}\) 在 RR 的质量和、\(E40i(2),B40i(2)\) 的分母中都不单独出现。对 \(\alpha_4=\epsilon\ll1\)，令 \(\rho=r\epsilon\)，四种小量为 \(t,r,c,\epsilon\)。原十条边对最后一种的新权是
\((0,1,2,1,1,1,0,2,1,2)\)，另一端交换 3,4。[精确检查](../results/v7ds.json) 逐分母验证同时最低幂，得到两端 RR 皆为 \(-5\)，故 \(bc\lambda^4D_{\rm RR}\) 未乘测量时有界。\(E40i(2),B40i(2)\) 皆为 \(-4\)。\(E40i(1),B40i(1)\) 分别为 \(-4,-3\)，但前者的 \(-4\) 系数恒为零。故乘 \(bc\lambda^2\) 后只剩一个可能的 \(1/r\)。第二节第 4 项中的行列式现在为 \(O(\epsilon\sqrt{tr})\)，乘 \(t/(r\epsilon)\) 后有界。其余 \(Q30\) 界不变。

DAK(5,4,3) 中 \(x-1=O(\rho), y=O(\rho/\alpha_4), z=O(\rho/\alpha_3)\)。故
\[
 \mathbf v-R\mathbf n=O(\rho R+\rho/\sqrt\epsilon)=O(\sqrt\rho),\quad
 s_{1s}/\lambda=1+O(\sqrt\rho).
\]
固定较小分数腿的 \(\mathbf k_i\)，对 \(R\mathbf n\) 与另一腿 \(\mathbf k_j\) 求导，上式第一项的误差导数仍为 \(O(\sqrt\rho)\)。这来自 \(\partial_{R\mathbf n}\tilde\alpha_i/\tilde\alpha_i=O(\rho/\sqrt{\alpha_i})\)，且较大分数腿的分母在有界正区。故式 (3) 的坐标变换与积分界保持一致。在较小分数腿上令 \(\mathbf k_i=\sqrt\epsilon\,\mathbf l_i\)，\(d^2\mathbf k_i/\epsilon=d^2\mathbf l_i\) 的区域有界，留下 \(d\epsilon\)，没有分数端点的附加对数。

### 7.2 先消去 5 时的统一自旋界

设先从 1 消去 5，保留 \(p=p_3\) 与输出 \(K\)，另一输出为 \(I\)。令
\[
 B=s_{Ip}+s_{IK}\asymp\lambda,\quad C'=s_{Jp}+s_{JK},\quad
 j=\sigma/\lambda^2,\quad \sigma=s_{pK},\quad
 \chi=\sigma/(BC'),\quad x=s_{Ip}/B,\quad y=s_{Jp}/C'.
\]
整体归一化因子在以下界中均可吸收。\(B\asymp\lambda\) 由 \(s_{1345}\asymp\lambda\)、\(\sigma=O(c\lambda)\) 得到。\(I\) 与 \(P\) 的方向差 \(O(\sqrt{bc}+\lambda)\ll\sqrt{\epsilon}\)，故 \(x\gtrsim\alpha_3\)。定义
\[
 {\cal R}=\lambda^3\{(B40\, W_4)_{\rm switch}-E30(TW_3)_{\rm it}\}.
\]
总有 \(|{\cal R}|\lesssim1/j\)。当 \(j\) 足够小而开关打开时，
\[
 |{\cal R}|\lesssim\frac{\sqrt\chi}{j}
 \lesssim\frac1{\sqrt{(C'/\lambda)j}}.
 \tag{5}
\]
这里常数不依赖 \(x,1-x\) 的正下界。论证如下。

- \(BC'\sigma B40\) 中令 \(y=x+\sqrt\chi\,w\)。由次级对静系的两个硬方向夹角得 \(w=O(1)\)。提取 \(\sigma\) 后原分子在 \(\sqrt\chi\) 的零次、一次都消失，剩下的分母只含 \(1+\sigma/B,1+\sigma/C'\)。故第三节的自旋展开乘 \(BC'\) 后余项一致为 \(O(\sqrt\chi)\)。九十度旋转所用的轴与硬方向差为 \(O(\sqrt\chi)\)。用次级对静系的单位矢量直接表达 \(w\)，它的首项正比于该单位矢量在硬方向切平面上的一个分量，旋转后变成正交分量，不需对 \(\sqrt{x(1-x)}\) 求导。
- \(W_4=O(\min(B,C'))\)。对 \(B\ge C'\)，固定 \(x\)，把 \(y\) 换为 \(x\) 引起的误差为 \(O(C'\sqrt\chi)\)。对 \(C'\ge B\) 反过来固定 \(y\) 即可。单个测量 \(s f(s/(x_i x_j))/(2z)\) 等于 \(x_i x_j f(s/(x_i x_j))/2\)，对 \(s,x_i x_j\) 的一阶导数有界，零能附近也满足同一 Lipschitz 界。取 \(x=y,\sigma=0\) 则恰为并腿测量。补回 \(\sigma\) 只产生 \(O(\sigma)\) 的误差。
- \(TW_3\lesssim1/B\) 由簇质量下界得到，且 \(\sigma E30\) 有界。若 \(j\) 小，第二次 DAK(I,K,p) 取 \(\theta=\sigma/B\)，有 \(\theta/x\lesssim\lambda j/\epsilon\lesssim c j\)。故 \(\rho_{\rm DAK}-1=O(\theta^2/x), x_{\rm DAK}-1=O(\theta), z_{\rm DAK}=O(\theta/x)\)。代入最后一腿与 \(J\) 的内积，
\[
 C'_{\rm it}-C'
 =(1-x_{\rm DAK})s_{IJ}-C'[y_{\rm DAK}(1-y)+z_{\rm DAK}y],
 \qquad y_{\rm DAK}=\theta/(1-x+\theta).
\]
利用 \(|y-x|\lesssim\sqrt\chi,\ \theta=C'\chi\)，得 \(O(C'\sqrt\chi)\)。另一条边改变 \(\sigma\)。于是 \(TW_3\) 与共线值的差为 \(O(\min(B,C')\sqrt\chi/(BC'))\)，可直接用三体测量式检查。再用 \(\sigma E30=x^2+(1-x)^2+O(\theta)\)，即得 (5)。当 \(\chi\) 不小时用 \(1/j\) 界足够。

### 7.3 两种相反的分数端点

写 \(\mathbf V=\mathbf K_\perp/\lambda,\ A=2P\cdot K/\lambda\)。由首次 DAK 得 \(A\asymp\alpha_4+t\)，且
\[
 \mathbf V=(1-z)\mathbf k_4+
 \frac{t R}{t+c\tilde\alpha_4}\mathbf n,\qquad
 j=\frac{\alpha_3}{A}
 \left|\mathbf V-\frac{A}{\alpha_3}\mathbf k_3\right|^2.
\]
在此 \(z=O(c)\)，令 \(d=Rt/(t+c\alpha_4)\)。

- **平移小分数腿** \(\alpha_4=\epsilon\)。\(bc\,A30(1,5,4)\lesssim 1+t/\epsilon\)。若 \(t\gg\epsilon\)，\(d\asymp R\)、\(j\asymp1/\rho\)，乘 \(1/j\) 后有界。若 \(t\lesssim\epsilon\)，只需处理 \(j\ll1\)，这要求 \(d\asymp\sqrt\epsilon\)。此时 \(t\gtrsim\rho\epsilon\)，\(w'\asymp ct/\epsilon\gtrsim\lambda\)，平方根开关打开。以 \(\mathbf u=(\mathbf V-A\mathbf k_3/\alpha_3)/\sqrt\epsilon\) 积 \(db/b\,d\varphi\)，则 \(j\asymp|\mathbf u|^2\)。\(C'/\lambda\ge\beta_3\)，所以式 (5) 的局部界为 \(O(1/(\sqrt{\beta_3}|\mathbf u|))\)。\(\mathbf k_3\) 的二维积分连同 \(\mathbf u\) 的二维积分均有限。
- **保留小分数旁观腿** \(\alpha_3=\epsilon\)。此时 \(bc\,A30(1,5,4)\lesssim1\)。危险的小 \(j\) 要求 \(d\asymp1/\sqrt\epsilon\)，故 \(w'\asymp ct\gtrsim\lambda/\epsilon\)，开关打开。令 \(\mathbf u=\sqrt\epsilon(\mathbf V-A\mathbf k_3/\alpha_3)\)，仍有 \(j\asymp|\mathbf u|^2\)，且 \(C'/\lambda\gtrsim1\)。

上述两个换元的 Jacobian 在危险区有一致上下界。具体地，对 \(\log b,\varphi\) 求导，\(\tilde\alpha_4/\alpha_4-1=O(\sqrt{t\rho/\alpha_4})\) 与 \(z=O(c)\) 的界保持。\(A=\alpha_4+t+O(c\alpha_4)\)，误差导数也同阶。第一种情况下 \(\mathbf u\) 的非常数部分为 \(d\mathbf n/\sqrt\epsilon\) 加导数 \(O(\sqrt{\delta}+c+\sqrt\epsilon)\) 的修正，第二种为 \(\sqrt\epsilon\,d\mathbf n\) 加导数 \(O(\sqrt\delta+c)\) 的修正。径向对数斜率介于 \(1/2,3/2\)，故固定大小的环带上可用有限个统一坐标片。每个危险环带对 \(db/b\) 只占常数宽度。

若两个 \(\alpha_i\) 均有正下界但 \(\beta_i\) 允许趋零，则 \(d_0\asymp1\) 由 \(u\asymp1\) 保证。只需在 \(d\asymp1\) 上用未乘分数幂的相对斜率坐标 \(\mathbf V-A\mathbf k_3/\alpha_3\)，式 (5) 同样给 \(O(1/(\sqrt{\beta_3}|\mathbf u|))\) 的界。

从 2 消去 5 时，\(K\) 与 \(P\) 点积可能变小，需另核实 \(p\) 不会追上 \(K\)。此时 \(2J\cdot K\asymp c\)，DAK(2,5,4) 的 \(y=O(\lambda)\)，\(\rho_{\rm DAK}-1=O(\lambda c/\beta_4)\)。由 \(\beta_4\gtrsim\lambda\) 得
\[
 |\mathbf K_\perp|/\sqrt{\lambda c}
 \lesssim\sqrt t+\sqrt\rho+\sqrt c .
\]
例如 \(z\) 中乘 \((\rho_{\rm DAK}-1)c/(\lambda(\beta_4+c\alpha_4))\) 的项，保留 \(\rho_{\rm DAK}-1=O(\lambda c\alpha_4^2/\beta_4)\) 即得此界。由 \(\alpha_3\gtrsim\rho\) 即知 \(j\asymp\alpha_3/\rho\)。这里与 \(P\) 相邻的三体簇不变量是 \(s_{Pp}+s_{PK}+\sigma\ge\lambda\alpha_3\)。即使用此下界，\(B40 W_4\) 仍由 \(1/(\sigma c)\) 控制，因 \(W_4\lesssim\min(B,C')\) 抵消较小的簇分母。迭代的胶子能量至少为常数乘 \(c\)。故 \(bc\,A30(2,5,4)\lesssim t/\alpha_4\) 与 \(1/j\) 界的乘积为 \(O(t\rho/(\alpha_3\alpha_4))=O(1)\)。

综上，去掉 \(\epsilon<\epsilon_0\) 的贡献在每个倍频壳一致为 \(O(\epsilon_0)\)。若去掉 \(\beta_i<\beta_0\)，式 (3) 的二维 \(1/|\mathbf w|\) 及式 (5) 的 \(1/\sqrt{\beta_i}\) 在小角盘上积分至多 \(O(\sqrt{\beta_0})\)。由此可在非有序锥的原始软角域先取 \(\eta\downarrow0\)，得到本节开头的系数。常数依赖 \(u_0\)，不能令 \(u_0\) 随 \(\eta\) 一起趋零。

[独立射线](../src/v7ds_check.py) 另用 \(c=\sqrt\lambda,\epsilon=\lambda^{1/4}\)，解两个 DAK 斜率方程，令 \(\mathbf V/A-\mathbf k_3/\alpha_3=\epsilon(3,4)/5\)。两支的 \(j\sim4\epsilon^3/15\)。\(\lambda=10^{-16}\) 时，平移小分数腿的原始与平方根开关缩放核约为 \(1.18127\,10^9,3.70650\,10^5\)，保留小分数旁观腿时为 \(-1.47475\,10^5,-11.0767\)。此项用上文的稳定探针，仅检验局部缩放。

## 8. 固定宽软切截的有序锥和接缝

同样保留 \(u/(E_3+E_4)^2\ge u_0>0\) 及 \(s_{34}=\min s_{ij}\)。本节补上
\[
 \Delta=\lambda/b\le T,\qquad \tau=b/c\le \tau_0,\qquad c\le c_0 ,
\]
其中 \(T<\infty\) 任意，\(\tau_0,c_0\) 可依赖 \(T,u_0\) 并充分小。与第七节选相交的固定 \(T\) 即覆盖接缝，有限重叠带仅有单对数。结果是两个共线角点在上述**固定宽软切截、真实原始角域**上给
\[
 \boxed{\ [\sqrt\eta\log^2(1/\eta)]_{\rm 两角点,\ 宽软}
       =\frac{5}{48}{\cal I}_f(u_0) .\ }
 \tag{6}
\]
例如 \(u_0=.03,\ M_0\) 为 \(-1.28239786145\)。式 (6) 不需要先切掉真实硬软角。仍未证明与 \(u_0\downarrow0\) 的交换，也没有覆盖在本锥外、至少一个硬比例大于固定小常数的边带。

### 8.1 把参考轴改到胶子上

取 \(p_5=cP,\ p_2=J,\ p_1=P+\tau J+\sqrt\tau n_\perp\)。相对原来只差硬体系内的平滑换坐标，且硬边仍是 \(1,b,c\)。令
\[
 v_i=2P\cdot q_i,\qquad a_i=2p_1\cdot q_i,\qquad
 \beta_i=2J\cdot q_i,\qquad \epsilon=\min v_i,\qquad v_3+v_4=1.
\]
因 \(s_{i5}\ge s_{34}\)，有 \(\epsilon\gtrsim\Delta\tau=\rho\)。\(a_i=v_i+\tau\beta_i-2\sqrt\tau\,\mathbf n\cdot\mathbf k_i\)，特别有 \(a_i\lesssim v_i+\tau,\ v_i\lesssim a_i+\tau,\ a_i,\beta_i\gtrsim\lambda\)。若 \(v_i=\epsilon\ll1\)，另一软腿记 \(j\)，则
\[
 a_i=\tau\beta_i+O(\epsilon+\sqrt{\epsilon\tau}),\qquad
 u=\beta_i v_j+O(\sqrt\epsilon).
\]
宽软切截下 \(u,\beta_3+\beta_4,a_3+a_4\asymp1\)。

### 8.2 真实树与 \(E\) 的端点消项

分别取未测量的 \(bc\lambda^4D_{\rm RR},\lambda^4 E40i(k),\lambda^4 B40i(k)\)，\(k=1,2\)。对每个这样的 \(F\) 有
\[
 |F-F_{\Delta=0}|\lesssim \Delta/\sqrt\epsilon .
 \tag{7}
\]
为证明它，先取 \(i=4\)。分母抽去单项式后，除了显式的 \(s_{45}\) 外，和分母都含同时达到所需最低幂的项，且在本区有正下界。把余下各项写成 \(\Delta^n\tau^p\epsilon^{-m}a_4^\ell\) 乘有界光滑函数。三个事实如下。

1. [v6ds 的三重计幂](v6ds.md) 给 \(n,p\ge0\) 及无负的 \(c\) 幂。令 \(s_{45}\) 在 \(\lambda\) 上再多一次，十边权为 \((0,1,1,0,1,1,0,2,1,2)\)，三个裸核都不低于 \(-4\)，故 \(n\ge m\)。令 \(s_{45}\) 和 \(s_{14}\) 在 \(\tau\) 上都再多一次，即第七节所验的 \((0,1,2,1,1,1,0,2,1,2)\)，得到 \(p+\ell\ge m\)。交换软标号也成立。
2. 若 \(\epsilon\ge\tau\)，用 \(a_4=O(\epsilon)\) 即知所有 \(n>0\) 项为 \(O(\Delta)\)。若 \(\epsilon<\tau\)，用 \(a_4=O(\tau)\) 和 \(\Delta\tau/\epsilon\lesssim1\)，所有 \(n>m\) 项仍为 \(O(\Delta)\)。\(n=m=0\) 项用平滑差分即可。
3. 对剩下的 \(n=m>0\)，要检验当 \(\Delta,\epsilon\) 同比例下降时的留数。取 \(q_4=\kappa p_5\) 的零阶关系 \(a_4=\kappa b,\ \beta_4=\kappa c,\ u=\kappa s_{35}/\lambda\)，保留 \(s_{45}/\lambda^2\) 为独立正变量。[程序](../src/v7ds.py) 重新抽取完整 CDR 树，每端各有 28 组分母贡献，两侧交叉乘积各 105 项，差严格为零。所得值恰为 [v5ds 双软首项](v5ds.md) 在上述共线关系下的值，且不依赖 \(s_{45}/\lambda^2\)。\(E40i,B40i\) 也各自如此。因此在 \(n=m>0\) 的项中先取 \(\Delta=\epsilon=0\) 的正则因子、把 \(a_4/\tau,u\) 代为共线值后，每个 \((\Delta/\epsilon)^m\) 的系数均消失。代回误差至多
\[
 O\!\left((\Delta\tau/\epsilon)^m
          [\Delta+\epsilon+\sqrt{\epsilon/\tau}]\right)
 =O(\Delta/\sqrt\epsilon).
\]
这里 \(v_3=1-\epsilon\) 与 1 的差也只给 \(O(\epsilon)\)。这证明式 (7)。没有仅凭固定 \(\epsilon\) 的展开交换极限。

### 8.3 三体映射与硬测量

\(W_5-W_{\rm hard}=O(\lambda)\)，\(W_{\rm hard}=O(b)\)。\(E_G\) 的 DAK2(5,3,4,k) 与通常硬边极限一样有界，因其末两输入的分母分别含 \(a_i+cv_i+\lambda u\) 等项时，相应的比值在 \([0,1]\) 内。具体地，\(k=1\) 时记 DAK2 的两个中间系数为 \(r_i\)，有 \(1-r_i\lesssim c v_i/(a_i+c v_i+\lambda)\)，并不要求它总为 \(O(c)\)。其初、末硬系数可直接从原式估计。\(s_{5i}\lesssim\lambda c,\ s_{1i}\lesssim\lambda,\ s_{15}=b,\ s_{34}=O(\lambda^2)\)，故 \(\rho_{\rm DAK2}-1=O(\Delta^2 c)\)，最后乘 \(p_1\) 的系数为 \(O(\Delta c)\)。第一硬系数与 1 相差 \(O(\Delta)\)。胶子输出的横动量在 \(p_1,J\) 基底中与原来之差为 \(O(\Delta\sqrt{bc}+\lambda)\)。更具体地，首硬系数的分子为
\[
 (1+\rho_{\rm DAK2})s_{5134}
 -(2s_{13}+s_{34})r_1-(2s_{14}+s_{34})r_2
 +(s_{53}s_{14}-s_{54}s_{13})(r_1-r_2)/b .
\]
\(s_{1i}(1-r_i)\lesssim\lambda c+\lambda^2\)，因此首硬系数等于 \(1+O_T(\Delta c)\)，横动量误差相对 \(O_T(\Delta c+\Delta\sqrt\tau)\)。固定 \(T\) 后取 \(c_0,\tau_0\) 足够小，利用胶子邻边 \(s_{5134}\asymp b\) 即得能量下界 \(\gtrsim c\)。\(k=2\) 同理，以 \(c\) 作硬分母且簇质量本身已给下界。由三体测量公式，
\(c(TW_3)_{E_G}=c(TW_3)_{\rm hard}+O_T(\Delta)\)。
附加的 \(\lambda^4E30\,Q30\) 为 \(O_T(\Delta)\)。

\(E_A(1)\) 只需证明 \(x_g\gtrsim c\)。在 DAK2(1,5,4,3) 里按原程序顺序记六个输入为
\[
 (A,B,C,D,E,F)=(b,\lambda a_4,\lambda c v_3,\lambda^2u,\lambda c v_4,\lambda a_3),\quad S=\sum A_i.
\]
有 \(r_1\lesssim_T c,\ r_2 B\le D\)。令 \(R_0=r_1+r_2\)。因 \(a_3\) 小时 \(a_4\asymp1,\ r_2=O(\lambda)\)，得
\[
 R_0\frac{AD+BC+FE}{FS}\lesssim_T c,\qquad
 r_1\frac{AC}{FS}\lesssim_T c,\qquad r_2\frac{BD}{FS}\lesssim_T c .
\]
例如第二个界用 \(r_1\lesssim\Delta c,\ v_3\lesssim a_3+\tau,\ a_3\gtrsim\lambda\)。故 \(\rho_{\rm DAK2}-1=O_T(c)\)，末系数 \(y\) 满足 \(\lambda |y|\lesssim_T cb/(a_3+b)\)，因 \(a_3+c v_3\gtrsim a_3+b\)。在 \(p_1,J\) 基底中，胶子输出的横动量与原来之差至多 \(O_T(c\sqrt{bc}+\lambda+c\sqrt b)\)，小于原横动量的一半。与 \(p_1\) 的内积至多 \(O_T(b)\)，无质量条件遂给能量下界。\(E_A(2)\) 直接用簇质量。于是 \(E_A\) 对应的缩放贡献由式 (7) 控制在 \(O(1/\sqrt\epsilon)\)，RR 和 \(E_G\) 的共同硬首项抵消后也同阶。

### 8.4 两个首次 DAK

先消去次级对的 \(G30\) 项中，第三节所需的实际坐标只涉及 \(g,s\)。与第七节一样，\(\mathbf g_\perp/\lambda=O(\rho/\sqrt\epsilon)\)（现以胶子为原轴），\(s_{1g}/b=1+O_T(\rho)\)，\(s_{1s}/\lambda\asymp1\)，\(s_{gs}/(c\lambda)\asymp1\)。改变较大分数腿的横坐标仍把 \(\mathbf s_\perp/\lambda\) 变成单位 Jacobian 加 \(O(\sqrt\rho)\) 的坐标。因而 \(A40,sd30\) 的联合估计可直接在这组**实际输入**上用 [v6ds 第 2、4 节](v6ds.md) 的有序界。其证明只用到上述硬软比例、实际映射角及 \(G30=O(\lambda^{-2})\)，无需对首次 DAK 的系数在固定原始角上求导。尤其在 \(s_{2s}\) 极点处，先保持 \(g,s/\lambda\) 固定作软差分。C(1)、D(1) 输出的胶子相对 \(p_1\) 的横动量仍为 \(\asymp\sqrt{bc}\)，因 \(s_{1s}\asymp\lambda,\ s_{gs}\asymp c\lambda\)，横向修正 \(O_T(c\sqrt{bc}+\lambda)\)。若 \(\Delta\) 有正下界，只需做实际角的一次差分。整个缩放后的 \(G30\) 组因此有 \(O_T(1+1/|\mathbf s_\perp/\lambda|)\) 的角积分界。

最后检查先消去 5 的两种 DAK(k,5,4)，另一软标号交换。两者第二输出 \(K\) 的能量均为 \(\asymp_T c\)。与原胶子的夹角在严格有序区可以控制得远小于 \(\sqrt\rho\)，但在接缝区可能与其同阶。对 \(k=2\) 用第七节末的横动量界，因现在 \(p_5\) 无横动量，右边仅有 \(\sqrt\rho+\sqrt c\)。对 \(k=1\) 记 \(U=b,V=\lambda c v_4,W=\lambda a_4,\ y=V/(U+V)\)。由 DAK 直接得
\[
 2p_5\cdot K=V-\frac{UV(1-y)}{U+W}+\frac{UV y}{V+W}
 -\frac{(\rho_{\rm DAK}-1)(U+V+W)W(U-V)}{2(U+W)(V+W)} .
\]
当 \(v_4\lesssim\sqrt\tau\)，丢去负项得 \(O(\lambda c\sqrt\tau)\)。又 \(b(1-y)\le 2p_1\cdot K\le U+V+W\)，且 \(|\sqrt{2p_1\cdot K}-\sqrt{2\tau J\cdot K}|\le\sqrt{2P\cdot K}\)，即有 \(2J\cdot K\asymp_T c\)。其余区域 \(a_4\asymp v_4\)，\(1-z=O_T(1), 1-x=O_T(c)\)。在胶子横平面上，实际需用 \(1-x=O_T(\Delta c v_4)\)，故 \(|\mathbf K_\perp|=O_T(\Delta c\sqrt\tau+\lambda)\)。还可从 \(2J\cdot K=c(1-y)+(1-x)+(1-z)\lambda\beta_4\) 看到 \(1-x\) 可能为 \(O(c)\)，应保留其系数。对这一区域，\(\rho_{\rm DAK}-1=O_T(\Delta c^2 v_4)\) 且
\(1-x=-V/(U+W)+O_T(\Delta c^2 v_4)\)。
于是 \(2J\cdot K/c=1-\Delta v_4/(1+\Delta a_4)+O_T(c+\tau)\) 有正下界。

在 \(\Delta\) 足够小的严格有序区，\(K\) 的横动量除以 \(\sqrt{\lambda c}\) 至多 \(O_T(\sqrt\Delta+\sqrt\rho+\tau^{1/4})\)，故 \(\sigma=s_{3K}\asymp\lambda c v_3\)。对 \(k=2\) 这一结论在接缝区也成立。两种情况下，\(A30(k,5,4)\lesssim_T1/(c\lambda v_4)\)。映射后与 \(K,3\) 相邻的两个簇分母至少有一个为 \(\gtrsim_T c\)，因为 \(K\) 近胶子且与 2 远离。由第七节的未配对界 \(B40 W_4\lesssim1/(c\sigma)\)。对 \(k=2\)，迭代项也有同一界。对 \(k=1\)，第二次 DAK(I,K,3) 的另一辐射分母 \(s_{I3}\) 可以很小，因此即使用较弱的 \(E30 TW_3\lesssim1/(b\sigma)\)，仍足够。两支合计缩放后至多
\[
 C_T\,\frac{\lambda}{c\,v_3v_4}\lesssim_T1 .
\]

在 \(k=1,\ \Delta\) 有正下界的接缝区，若 \(v_4\lesssim\sqrt\tau\)，或 \(v_3\gg_T\rho\)，上述可比性仍成立。只需另看 \(v_3\asymp_T\rho\)。此时 \(v_4\asymp1,\ \beta_3\asymp1\)，可改变软径向归一化，固定 \(v_4=1\)，从而 \(K\) 不再依赖 \(q_3\)。令
\[
 \mathbf l=\frac{\mathbf k_3-\beta_3\mathbf K_\perp/(2J\cdot K)}{\sqrt\rho},\qquad
 j=\frac{\sigma}{\lambda^2}
 =\frac{2J\cdot K}{\lambda\beta_3}
 \left|\mathbf k_3-\frac{\beta_3\mathbf K_\perp}{2J\cdot K}\right|^2
 \asymp_T|\mathbf l|^2 .
\]
在固定 \(\beta_3\) 下积分测度正比于 \(\rho d^2\mathbf l\)。若 \(j\) 有正下界，前述粗界已足够。若 \(j\) 足够小，\(s_{IK}\asymp_T b\) 保证 \(K\) 与 \(I\) 夹角为 \(\asymp_T\sqrt\rho\)，故 \(s_{I3}\gtrsim_T\lambda\rho\)。第七节自旋证明所需的 \(B\asymp_T\lambda,\ C'\asymp_T c,\ x\gtrsim_T\rho\) 均成立，且 \(w'\asymp_T c\) 保证开关打开。\(bc\,A30\lesssim_T1\)，由式 (5) 只剩 \(1/|\mathbf l|\) 可积界。

至此有序区和接缝区内真实小分数的余项由 \(1/\sqrt\epsilon\) 及实际两维映射角的一次反幂控制。小分数区域的测度是 \(d\epsilon\) 乘有界角测度。与第七节相同的壳积分和切截去限给有序面积 \(1/2\)，接缝宽度为常数而面积系数为零。两个光锥基底的径向标度在小 \(\tau\) 时之比趋 1，因此伸缩分界的常数不会改变双对数。若宽软切截在最终事件静系计算，在角点仅改变一条趋于零厚度的边界带，上述一致可积界允许略去。合并第七节得到式 (6)。

[实点复核](../results/v7ds_check.json) 在此基底取 \(c=10^{-4},\lambda=10^{-14},\mathbf n=(1,0)\)，固定 \(q_3=(-3,0,4,5)/30\)，另取 \(q_4=P+\epsilon J+(0,0,\pm\sqrt\epsilon,0)\)。当 \(\tau=10^{-4}\) 时，\(\epsilon=10^{-6},10^{-8},10^{-9}\) 的正负平均依次为 \(-11.207010,-11.207172,-11.207173\) 附近。数值只作趋势诊断，式 (7) 用的是直接代数消项。
