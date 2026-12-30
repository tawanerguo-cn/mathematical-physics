# 六个裸五体颜色的三重条件积分

## 1. 被积量与物理支

约定和整体常数沿用 [v7energy](v7energy.md) 第 1、3 节。这里把 \(z,T,r_1,r_2,q_1,q_2\) 固定。\(S=T(1-z)/[z(1-T)]\)，\(H=1-z(1-S)(1-v),\ U=v(1-v)\)。给每个颜色定义
\[
 \mathcal K(\epsilon)=\int_0^1 dv\int_b^c dt\,
 (U/H)^{-2\epsilon}t^\epsilon G(t)^{-1/2-\epsilon}
 \left\langle\frac{U^2}{H^3}\sum_{\pi\in S_5}
 \frac{\mathcal M_\pi(s,4-2\epsilon)}{12}\right\rangle_y,
 \qquad G=D_1D_2 .
\]
\(a<b<c<d\) 是两个横向三角形的四个端点，\(G=(t-a)(t-b)(c-t)(d-t)\)。\(y=2u-1\)，u 服从归一化 Beta\((-\epsilon,-\epsilon)\)，先在负实 \(\epsilon\) 定义。标号 0、1 被测，2、3、4 是旁观腿。12 来自每个无序对的两种顺序和旁观者的六种排列，矩阵元已含末态对称因子。此处未乘外部常数、\(dS\,dr_1dr_2dq_1dq_2\) 或虚反项。固定标签的值是对称化后的密度，等价性用到外层积分的置换对称。

以下除专门说明均算 \(\mathcal K(0)\)。设 \(X=t h_{13}\)（旁观腿改记 1、2、3），\(m=t x_c\)。归一化方位平均是 \(g=(X-m)^2-G/4=0\) 两根的半迹。把每条边替换成 \(tH s_{ij}\) 后，五体树分子的次数等于传播子数减二，故只需外乘 \(t^2U^2/H\)。[原始求和](../src/v8full.py) 在这个二次商环统一分母，再用共轭乘积消去 X。十个探测对、全部四个树来源的结果为
\[
 \mathcal K_c(0)=\int_0^1 dv\int_b^c \frac{dt}{\sqrt G}\frac{A_c(v,t)}{B(v,t)} .
\]
式中颜色下标与上限用法由位置区分。[精确系数](../results/v8kernel.json.gz) 为一个非退化物理点的多项式，随 [v7 样本](../src/v7energy.py) 取 \(z=3/5,S=290/579\)，
\(r=(5/26,3/13,15/26), q=(25/52,10/39,41/156)\)。B 的双次数为 (60,43)，各 A 至多 (62,46)。这两个次数是精确约分的结果。代码没有用积分值拟合有理函数。另一条 [独立路径](v8ell.md) 使用原始单项式和不变量检查。

## 2. 先积横向尺度

记
\[
 M_i=\int_b^c\frac{t^i dt}{\sqrt G},\qquad
 J(p)=\int_b^c\frac{dt}{(t-p)\sqrt G},\qquad
 k=G_3/2,\quad C_*=M_2+kM_1 ,
\]
\(G_i=[t^i]G\)。对 B 的每个因子，t 次数至多二。由 \(d(\sqrt G/(t-p))\) 在两端消失得
\[
 G(p)J'(p)+G'(p)J(p)/2=C_*-(p^2+kp)M_0=:\mathcal P(p).
\]
对固定极点 \(p=0\) 还需再求一次导数。三次多项式余项由 \(\int_b^c G'/\sqrt G=0\) 消掉。实现中用 \(d(\sqrt G/(t-p)^{j-1})\) 直接递推第 j 阶极点。对 \(A/B\) 作部分分式，若 \(B=f^2 D,\ f(p)=0\)，则
\[
 c_2=\frac{A}{D f_t^2},\qquad
 c_1=\frac{A_tD-AD_t}{D^2 f_t^2}-\frac{A f_{tt}}{D f_t^3}
\]
在根处求值。故相应答案是 \(C_p J(p)+c_2\mathcal P(p)/G(p)\)，其中 \(C_p=c_1-c_2G'(p)/(2G(p))\)。设 \(n=(c-b)/(c-a),\ \mu=n(d-a)/(d-b),\ w=2/\sqrt{(c-a)(d-b)}\)。令 \(t=a+(b-a)/(1-n\sin^2\theta)\)，得到
\[
 J(p)=\frac{w}{b-p}\left[\frac n{\nu} K(\mu)+
 (1-n/\nu)\Pi(\nu\mid\mu)\right],\quad
 \nu=n\frac{a-p}{b-p}.
\]
\(M_0=wK,\ M_1=aM_0+w(b-a)\Pi(n\mid\mu)\)，\(M_2\) 用 \(\Pi+n\partial_n\Pi\) 代入平方项。奇异的分解点取合并极限。复根按共轭取和。这在 [v8period](../src/v8period.py) 已实算。

## 3. 九个移动分母只需三种原函数

按 \(s=h_{12},h_{13},h_{23}\) 分类。每类只有三种移动值 \(s_m(v)\)，分别来自包含一个或两个测量腿以及对应旁观对的质量。掩码为 (13,14,15)、(21,22,23)、(25,26,27)。将该质量置零即可解出 s。前两种是 Möbius 函数，后一种为二次除以一次。固定质量与固定极点只贡献常系数椭圆积分乘 v 的有理函数。

令 \(c_0=(r_1+r_2)(q_1+q_2)/T\)。第一类 \(p=c_0-s\)，定义 \(Z=J(p)\)，\(\delta=G(p)\)，\(V=p^2+kp\)。另外两类将 \(X=t s\) 或 \(X=t(1-c_0+t-s)\) 代入 g，去掉因子 t 得
\[
 \mathcal H(t,s)=a_s t^2+b_s t+e_s,\qquad
 a_s=A_0-s,\quad b_s=s^2+B_0s+C_0,\quad e_s=D_0s+E_0 .
\]
由原始二次式 \(\mathrm{disc}_s\mathcal H=G(t)\)，\(k=-B_0-2A_0\)。设 \(\delta=b_s^2-4a_s e_s\)，\(p_\pm=(-b_s\pm\sqrt\delta)/(2a_s)\)，
\(U_\pm=\mathcal H_s(p_\pm,s)J(p_\pm)\)。下标在 \(\mathcal H_s\) 上表示偏导。因为 \(\mathcal H_s^2=G(p_\pm)\)，
\[
 U_\pm'=\mp\mathcal P(p_\pm)/\sqrt\delta.
\]
直接相加相减。恒等式
\[
 -b_s+ka_s=-a_s^2-b_{A_0},\qquad
 b_s^2-2a_s e_s-ka_sb_s=a_s\delta'/2+\delta+2a_s^2(b_s+D_0)
\]
给出
\[
 U_++U_-=L_0-M_0(s+b_{A_0}/a_s),\quad
 U_+-U_-=\sqrt\delta\,(2Z+M_0/a_s),\qquad V=b_s+D_0 .
\]
由此三类全部满足一个形式的方程
\[
 \boxed{\delta Z'+\tfrac12\delta' Z=V M_0-C_*},\qquad
 Z(s)=\frac{\sqrt{\delta(0)}Z(0)+
 \int_0^s (V(\xi)M_0-C_*)d\xi/\sqrt{\delta(\xi)}}{\sqrt{\delta(s)}} .
\]
边界由 s=0 的固定 J 得到，\(L_0\) 同理。沿负 s 实轴延拓。若 \(\delta=0\) 且 p 不在物理割上，差商正则，按连续支绕过。计算顺着 \(0\to(1/2+0.3 i)s\to s\) 分段重展。物理割对应非负 s，路径在其外。由 [恒等式和输运](../src/v8alphabet.py) 得 [三个四次式、初值、九种映射](../results/v8alphabet.json)，三个 v 上 45 个 J 与直接完全椭圆函数比对，最大缩放偏差 \(1.18\,10^{-54}\) 以下。

## 4. 能量积分的有限迭代表示

现在有
\[
 \mathcal K_c(0)=\int_0^1 R_c(v)dv+\sum_m\int_0^1 W_{cm}(v)Z_{i(m)}(s_m(v))dv .
\]
上式是至多长度二的代数迭代积分。\(R_c\) 是有理函数乘固定椭圆常数的线性组合，按第 2 节的有限部分分式算法求出，在所有移动项中将 Z 形式地置零即可。每个有理项的原函数由多项式、负整数幂和对数给出。若单项出现实伪极点，应在同一路径求和后取实极限，直接分开广义积分可能无定义。第一类的 \(W_{cm}=C_p\)。另两类 \(W_{cm}=\sqrt\delta[C_{p_+}/\mathcal H_s(p_+,s)-C_{p_-}/\mathcal H_s(p_-,s)]\)，也就是模 \(\mathcal H\) 的一次余式系数乘 \(\delta/a_s\)。[54 个有理权重](../results/v8weights.json.gz) 使用 [分式域消元](../src/v8weights.py) 得到。在三个有理 v 上独立取 t 留数复核。用 [v8iter](../src/v8iter.py) 求值时，移动项全部采用这 54 个有理函数和方程输运，常数项采用第 2 节的消元，最后用 82 点外层 Gauss 求和。[各色相对缩放偏差](../results/v8iter.json) 不超过 \(7.88\,10^{-34}\)，此处的偏差是比较值。

数值误差界另由不拆分能量奇点的算法得到。全部 v 分母根为实数，这是原质量的一次、凹二次结构和方位两实支的结果。已乘回验证 B 整除原分母的共轭积。在 \(v\in[-1/20,21/20]\)，\(t\in[0.31269,0.69828]\) 上对 B 的每个因子作精确 Bernstein 包围并细分。得到 \(|B|>8.30\,10^{-22}\)。对复 v，只要实部在此域，实根性质逐因子给同一下界。在映射到 [0,1] 的参数 \(\rho=3/2\) 的 Bernstein 椭圆，\(|v|\le 21/20\)，故以分子系数绝对和加权得到 \(\max |A_c|<3.34\,10^{32}\)。设两界精确比值为 M。[认证程序](../src/v8period.py) 用正权 Gauss 对次数 \(2N-1\) 的 Chebyshev 截断精确，积分和求积的两份余量合计至多
\[
 4M_0 M\,\rho^{1-2N}/(\rho-1).
\]
故也可把答案写成 \(Q_{N_0}+\sum_{j\ge0}(Q_{2^{j+1}N_0}-Q_{2^j N_0})\) 的收敛级数。\(N=260\) 时每色截断误差小于 \(3.75\,10^{-37}\)，再合并球算术舍入见 [结果](../results/v8period.json)。该界只对给定的条件积分有效。交叠边界会令椭圆参数趋近 1。

## 5. 亏格二分量及积分换序

对 \(s_m=r(v)/l(v)\) 为二比一的三种情况，记 \(f=r-sl\)，\(d_3(s)=\mathrm{disc}_v f\)。按单调分支换元，
\[
 W(v)\frac{dv}{ds}=R_0(s)+\frac{R_1(s)}{f_v},\qquad
 R_1=\tfrac12\operatorname{Tr}_{v} (Wl).
\]
因此外层一形式最多用两条曲线，分别是 \(Y^2=\delta\) 和 \(Y^2=\delta d_3\)。内层均用前者。原 v 上的八次式在该样本无重根，其亏格三并不要求独立的亏格三周期。换支点需带上 \(f_v\) 的符号和有向路径。

[程序](../src/v8hermite.py) 对 \(N/D\,ds/Y,\ Y^2=F=\delta d_3\) 分解
\[
 N/D=Fg'+F'g/2+\sum_j b_j/p_j+\sum_{\ell=0,1,3,4}c_\ell E_\ell+c_\infty s^2 .
\]
\(E_\ell\) 取 [v7energy 第 5 节](v7energy.md) 的无留数多项式基。普通因子 p 的 m 重极点用 \(g=u/p^{m-1}\)，模 p 解 \(-(m-1)F p'u\) 等于最高系数。分支因子用 \(g=u/p^m\)，改解 \((1/2-m)F'u\)。最后按最高次递降。每一步交叉相乘验证。对实际三色五味合并，[结果](../results/v8split.json) 给 48、48、47 个有限简单极点对，另有无穷远留数。因而不能整项写成曲线上亚纯函数的全微分。四个无留数系数依赖第三类代表的约定，不能单独作为最终谱含独立周期的证明。

另从 [v8trace](../src/v8trace.py) 不经完整 B 直接在 \(g=0,\ \widehat s_{0123}^2=0\) 中合并振幅，得 \(R=\operatorname{Tr}_v [f_v\mathrm{Res}_v(A/B)]\)，这里改取 \(f=\widehat s_{0123}\)，未作整系数归一。六色分别在 \(t=65/116\) 与 v7 按二次项比值换算后严格相等。反向令 \(f(v,p(v))=0\)，则
\[
 \mathrm{Res}_v(A/B)=-c_1/p'+\partial_t(c_2/p'),\quad
 P=\operatorname{Tr}_v(f_t C_p),\quad J_*=-\operatorname{Tr}_v(f_t c_2),\quad
 R=P+J_*'-F'J_*/(2F).
\]
这里 \(F=G D_3\)，因为 \(f_v^2=(1-S)^2D_3\)。[换序证书](../src/v8prym.py) 在有理函数域逐色验证，并核对所有留数和四个基系数。乘对数时全微分项须另加边界和对数导数，后者将 \(D_3\) 根式约掉。上面的完整 t 优先算法包含这些项。v 优先路径的六个内部伪极点、共同有限部分以及带源项十维方程见 [v8ell](v8ell.md)。
