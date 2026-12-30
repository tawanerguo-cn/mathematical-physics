# 一圈诱导三胶子切割的全角解

## 振幅和自旋求和

沿用 [统一约定](conventions.md) 和 [振幅清单](amplitudes.md)。下面只给 \(ggg\) 末态，整体因子为 \(\kappa\)，三阶展开参数为 \(a^3\)。
取 \(Q=1\)，写 \(x=s_{12},y=s_{13},w=s_{23}, x+y+w=1\)。三者均为正数。
输入为 [Gehrmann, Tancredi, Weihs, arXiv:1302.2630v3](https://arxiv.org/abs/1302.2630v3) pp. 3–5 (2.5–2.8),(2.18–2.19)，pp. 9–10 (4.2–4.8)，p. 18 (A.1–4)。
采用其电流展开 \(g_s a d^{abc}\sum e_f\)，只需要一圈 \(\epsilon^0\)，因该通道无树级源、无 UV 或 IR 极点，且一圈软、共线因子化的低点振幅均为零。下面的螺旋度系数取自该文，未重新计算圈图。这里独立进行自旋和、角分布积分、解析约化和包容检验。

定义
\[
D(x,y)=\operatorname{Li}_2(1-x)+\operatorname{Li}_2(1-y)+\log x\log y-\zeta_2,
\quad L_i=\ln i,\quad U=x+w,\quad V=y+w.
\]
三项 helicity coefficients 为
\[
\begin{aligned}
c&=2[x(1/V-2/w)L_x+y(1/U-2/w)L_y-(xV+yU)D/w^2],\\
r(x,y,w)&=2\left[y(1/U-1/w)-\frac{x(2y+w)}{w^2}L_x
-\frac{xy[w+U(2y+w)]}{U^2w^2}L_y
-\frac{x(2y^2+2yw+w^2)}{w^3}D\right],\\
s(x,y,w)&=-r(y,x,w).
\end{aligned}
\]
这些是原文的 \(\alpha_1,\alpha_2,\alpha_3\)，用二对数反射恒等式改写。另有
\(\beta_1=2(1/y-1),\ \beta_2=2(1/w-1),\ \beta_3=-4\)。

各外腿旋量选实平面
\[
\lambda_1=(\sqrt{x+y},0),\quad \lambda_2=(-\sqrt{yw},\sqrt x)/\sqrt{x+y},\quad
\lambda_3=(\sqrt{xw},\sqrt y)/\sqrt{x+y}.
\]
它们满足 \(\sum_i\lambda_i\lambda_i^\dagger=I\)，\(\langle ij\rangle=\det(\lambda_i,\lambda_j)\)。
取初态轻子单位旋量 \(u,( -u_2^*,u_1^*)\)。用全出射动量时两个入射腿各自两种旋量都要乘 \(i\)，因此 (4.2) 第一项的 \([65]\) 与其它两项的相对符号要改变。
若 \(u_i'=(-\lambda_{i,2},\lambda_{i,1})\)、\(v_i=\lambda_i\)，令 \(S(a,b)=(ab^T+ba^T)/2\)。
忽略总体相位，右手轻子振幅为 \(u^T M u\)，其中
\[
 M_{+--}=\frac{c S(u'_2,u'_3)+\langle23\rangle[r S(u'_2,v_2)+s S(u'_3,v_3)]}{\sqrt{2xy}}.
\]
对取向平均，\(\langle |u^TMu|^2\rangle=\|M\|_F^2/3\)。
同一平均给出 \(\langle L^\mu_R L_R^{\nu*}\rangle=2P^{\mu\nu}/3\)，故每种螺旋度的光子投影和为 \(\|M\|_F^2/2\)。展开得到
\[
h(x,y,w)=\frac{(w+2xy)c^2+w[(Ur)^2+(Vs)^2-2c(Ur-Vs)+2(xy-w)rs]}{8xy}.
\]
(4.3) 之 \(++ +\) 对应 \(M=[-2U S(u'_1,v_1)-2V S(u'_2,v_2)-4\sqrt{yw} S(u'_2,v_1)]/\sqrt{2xyw}\)。
用 \(UV=x+yw\) 化简 \(\|M\|_F^2/2=2\)。加上宇称反演和轮换即得
\[
H=4+2[h(x,y,w)+h(y,w,x)+h(w,x,y)].
\]
这里的 \(H\) 对三变量置换不变。初次测试中漏掉入射 crossing 会产生虚假共线极点，例如 \(x=0.2,y=0.3\) 时错误结果为 122.70664835，修正后为 19.82817939，包容检验如下。

## 精确角分布

用三体相空间、\(1/3!\) 和 Born 投影，Dalitz 密度是 \(a^3\kappa H/48\)。三对贡献相同。固定 (1,2) 对，令
\[
 t=x_1,\quad b=1-zt,\quad x_2=(1-t)/b,\quad
 (x,y,w)=(zt(1-t)/b,\ (1-z)t/b,\ 1-t).
\]
量度约束给 \(t(1-t)/b^2\)，乘对权 \(t(1-t)/(2b)\)。交换 \(1,2\) 在 \(t\in(0,1)\) 上的变换是 involution，固定点为 \(T=1/(1+\sqrt{1-z})\)。
因此
\[
\frac{C_{ggg}(z)}{\kappa}=\int_0^T\frac{t^2(1-t)^2}{16(1-zt)^3}H(x,y,w)\,dt .
\]
此式可作独立数值检查。仅保留 \(H=4\) 一项，按对称性扩到 \((0,1)\) 并使用 Euler 积分，得到两种全同螺旋度贡献 \({}_2F_1(3,3;6;z)/240\)，已去 \(\kappa\)。
两端均没有由该通道引起的 plus 分布。自关联项由后述 Dalitz 加权积分给出，没有 \(\delta(1-z)\)。

## 消除积分的有限 GPL 和

下面给出完全代数化的系数生成规则。所有 GPL 沿正实轴取实连续分支，复字母成共轭对出现。
设 \(F(t)\) 为列向量，按权重升序收集
\[
1,\quad L_i,\quad D_{ij},\quad L_iL_j\ (i\le j),\quad
L_i D_{ij}, L_j D_{ij},\quad D_{ij}^2 ,
\]
其中 \(D_{ij}\) 遍历 \(D_{xy},D_{yw},D_{wx}\)。共 22 项。
令 \(r_0=1/z\)，字母集 \(\mathcal A=\{0,1,r_0,1\pm i\sqrt{r_0-1}\}\)。
把被积式写成 \(R(t) F(t)\)。有理行向量 \(R\) 就是上节显式的平方展开乘权；`results/amplitude_rational.json` 中给出十个基本系数，分母依次为 \((1-x),(1-y),w\) 的幂，分子列表每个三元组表示系数和 \(x,y\) 的幂。
对 \((x,y,w)=(ut,(1-u)t,1-t)\) 及其置换，十个有理系数在 \(t=0\) 至多二阶极点，乘 \(t^2\) 后正则，因此完整被积式至多 \(O(\log^4t)\)。

由
\[
 d D_{ij}=L_i\,d\log[j/(1-i)]+L_j\,d\log[i/(1-j)]
\]
和乘积法则得到 \(F'=A(t)F,\ A=\sum_{p\in\mathcal A}A_p/(t-p)\)，每个 \(A_p\) 为整系数严格下三角矩阵，按权重降一。
\(F_0\) 由取相应单项式时以
\[
(L_x,L_y,L_w,D_{xy},D_{yw},D_{wx})
\mapsto(\ln z,\ln(1-z),0,\ln z\ln(1-z)+\zeta_2,0,0)
\]
替换得到。这是 \(t^0\ln^0t\) 的系数。因此 \(F_n\) 的边界均确定。这里 \(F_n\) 表示 \(t^n\) 的多项式型对数系数。

求 \(R=P'+PA+\sum_p Q_p/(t-p)\)。从最高权分量到最低权分量，取当前 \(R_i\) 的部分分式，简单极点系数放入 \((Q_p)_i\)，其余的 \(c(t-p)^n\) 项写成原函数 \(c(t-p)^{n+1}/(n+1)\) 加到 \(P_i\) 中。多项式项按 \(p=0,n\ge0\) 同样处理。随后对所有低权列更新 \(R_j\gets R_j-P_i A_{ij}\)。这一步最多 22 轮，不需解拟合方程。将
\[
 B_p=\begin{pmatrix}A_p&0\\Q_p&0\end{pmatrix},\quad
 V_0=(F_0^T,0)^T
\]
记为增广矩阵和向量，\(e_{23}\) 选最后一个分量。最终全角解是

\[
\boxed{\displaystyle \frac{C_{ggg}(z)}{\kappa}
=P(T)F(T)-[t^0\log^0t]P(t)F(t)
+\sum_{j=1}^5\sum_{p_1,\ldots,p_j\in\mathcal A}
 e_{23}^T B_{p_1}\cdots B_{p_j}V_0\ G(p_1,\ldots,p_j;T).}
\]

\(G\) 采用首字母微分核 \(dt/(t-p_1)\) 和零字母切向基点 \(G(0^j;t)=\ln^j(t)/j!\)。增广后最长路径为 5，故此式是有限表达式。下端点取常数项是为中间各项分别定义原函数；总和可积，所有非恒定发散项随导数恒等式相消。若改变 \(P_i\) 的积分常数使 \(P_i(0)=0\)，则整个下端点常数项消失。当前实现允许不同原函数约定，用有限 Laurent 系数直接求常数项。

`src/amplitude_gpl.py` 的 `rational_ode` 执行上述约化。`pure_series` 用 \(V=\sum V_{nk}t^n\ln^kt\) 来同时求所有 GPL。设 \(B_0\) 取零字母，
\[
 V_{0k}=B_0^k V_0/k!,\quad
 (nI-B_0)V_{nk}=-(k+1)V_{n,k+1}
 -\sum_{p\ne0}B_p\sum_{j=0}^{n-1}p^{j-n} V_{jk}.
\]
先在 \(t=1/2\) 求值，再按 \(\Delta t\le(1-t)/2\) 的无奇点圆盘逐段延拓至 \(T\)，故对每个开区间 \(z\) 均收敛。保护位随 \(-\log_{10}\min(z,1-z)\) 增加，近端点宜传十进制字符串。精度参数是数值目标，不是严格区间误差界。

## 横向校验

- `src/amplitude_checks.py` 在六个 Cartesian 轴方向直接代入 GTW (4.2–4.3)，用相反方向成对消去轻子张量的反对称部分。旋量结果与 Gram 形式在六种置换下最大绝对差 \(2.51\times10^{-52}\)。三处复合参数的分解微分残差最大约 \(1.85\times10^{-47}\)。这些是同一输入振幅的两套代数计算。
- 对九个指定角度比较有限 GPL 与 \(t=Tu^5\) 后独立 104 点 Gaussian 求积，剥离 \(\kappa\) 后最大绝对差 \(1.16\times10^{-25}\)。\(z=0.99\) 时 52 点和 104 点差 \(4.60\times10^{-13}\)。没有统计误差。见 `results/amplitude_ggg.json`。
- 更强的独立归一化检验用 [JMS](https://arxiv.org/abs/2211.08446v2) §3.2 (3.60–61) 的全包容解析结果
\[
 I=-31/12+41\pi^2/144-8\zeta_3/3+7\pi^4/720-\pi^2\zeta_3/6+25\zeta_5/6.
\]
直接取 Dalitz 域 \(x<y<w\)，代换 \((x,y,w)=(uv,v,1)/(1+v+uv)\)，Jacobian 为 \(v/(1+v+uv)^3\)，取 \(u=U^6,v=V^4\) 并乘 6。\(50\times50\) 点积分与上述精确包容式误差 \(8.00\times10^{-18}\)。该检查不参与任何角度系数的确定。剥离 \(\kappa\) 后闭区间自关联系数约 \(0.12035715187816887\)，\(z(1-z)\) 矩约 \(0.01597562922494589\)，直接在二维积分中使用事件级权重计算，未用和规则反推。见 `results/amplitude_dalitz.json`。
- 运行 `python src/amplitude_reduce.py`，`python src/amplitude_checks.py --angles --moments`，`python tests/test_amplitude_ggg.py`，`python src/amplitude_poles.py`。仅需 Python、SymPy、mpmath 和上述 JMS 附件。无 pytest 时可直接运行测试脚本。

自关联和加权矩的独立解析计算见 [三胶子解析矩](moments_ggg.md)。本节保留直接二维求积供核验。
