# 对角色序内部双差的双软面

这是 [对角色序算法](v20np5fa.md) 的一项核查。实图角投影已经单独抽出，本页讨论余项中的能量取面。设四个径向变量依次为 \(r,s,x,y\)，其中 \(r,s\) 是两能量或共同能量与比值，\(x,y\) 是角变量。令 \(K_{12}\) 为角轴均有差、两条能量轴均取面的项，含角界变动带来的修正，亦即实图掩码 \(4,8,12\) 的和。令 \(K_{14}\) 只取两条未测胶子相邻时 \(r=0\) 并保留其能量比差的项，含掩码 \(6,10,14\)。不相邻时的第 14 号掩码含一般单软，故不并入这里。以下以 \(\nu^{-4}\) 至 \(\nu^0\) 的实际阶数称呼极点。

## 1. 强能序的端点

两未测胶子强序趋软时 \(N_5=4N_3\)。以三个硬列的能标 \((E_m,E_n,E_k)=(e^{t L}-1,e^{(1-t)L}-1,1)\)、\(L=-\ln(1-z)\)、\(H=z/(1-z)\) 计算三体密度
\[
 V(t)=\frac{L\,s_{ab}N_3}{2(1-z)z^2 H^3}.
\]
考虑[径向换元](../src/v20np5fa_flat.py)
\[
 E_i=\frac{\alpha_i r_i}{(1-r_i)(1-r_i+r_i\Omega_i/2)},\qquad
 \Omega_i=|p_i|^2+|q_i|^2.
\]
在固定的一片内，\(\alpha_i\) 等于 1 或趋近的测量腿的硬三体能标。当 \(r_i\to0\) 时，\(E_i/r_i=\alpha_i\) 与角坐标无关。对 \(r_i\in(0,1)\)，
\[
 \frac{d\log E_i}{d\log r_i}
 =\frac{1-r_i^2+r_i^2\Omega_i/2}{(1-r_i)(1-r_i+r_i\Omega_i/2)}>0.
\]
这样在 \(K_{12}\) 中，剥去角径幂后的直接双差逐阶恒为零。剩下角界修正的共同指数是
\(L_0=2\ln(E_g\alpha_i\alpha_j)-3\ln H\)，\(g\) 为剩下的硬胶子。


记变动的角面斜率为 \(a\)，另一角轴变量为 \(u\)，斜率为 \(b\)，上界比为 \(\exp(-D)\)。对参与改写的面，
\[
 D=\Lambda(u)-\eta\ln|1+\sqrt u\,e^{i\phi}|^2,\qquad
 \Lambda(u)=\ln(1+u)-\zeta_2\frac{u}{(1+u)^2}.
\]
仅右端三共线面 \(\eta=1\)，其余 \(\eta=0\)。角界修正的因子为
\((1-e^{-a\nu D})/(a\nu)\)。记角平均及 \(d\log u\) 积分为尖括号。由 \(\langle D\rangle=0\)，二阶极点为零。单极及常数为
\[
 U=\langle b\log u\,D-a D^2/2\rangle,\quad
 W+L_0 U=
 \left\langle \frac{b^2}2\log^2u\,D-\frac{ab}2\log u\,D^2+\frac{a^2}6D^3\right\rangle+L_0 U.
\]
每片乘 \(4V(t)/(a_r a_s)\) 后积分，\(a_r,a_s\) 是能量斜率。方位单独平均给
\(\overline{D^2}=\Lambda^2+2\eta\operatorname{Li}_2(u)\) 和
\(\overline{D^3}=\Lambda^3+6\eta\Lambda\operatorname{Li}_2(u)+12\eta\operatorname{Li}_{2,1}(u)\)。
最后一个 \(d\log u\) 矩是 \(12\eta\zeta(3,1)=3\eta\zeta_4\)。

## 2. 两软胶子的能量比

设链段为 \(L-i-j-R\)，记
\[
 P=|d_{Li}|^2,\quad Q=|d_{Lj}|^2,\quad R'=|d_{Ri}|^2,\quad S=|d_{Rj}|^2,\quad
 A=|d_{LR}d_{ij}|^2,\qquad p=\frac{PS}A,\quad q=\frac{QR'}A.
\]
用 \(u=E_i/E_j\) 并以 \(v=\ln(u\sqrt{P R'/(Q S)})\) 作变量。
由有序双软恒等式，减掉已计入的强序后
\[
 F(v)=N_5/N_3-4=2[C h+p(p-q)^2 h^2],\quad
 C=1-3p-q,\qquad h=\frac{1}{p+q+2\sqrt{pq}\cosh v}.
\]
两种能序正好覆盖 \(v\in\mathbb R\)。令 \(b=\ln[(\alpha_i/\alpha_j)\sqrt{P R'/(Q S)}]\)，有 \(\log s=-|v-b|\)。因此只需两个实积分
\[
 I=\int F(v)\,dv,\qquad J=\int|v-b|F(v)\,dv.
\]
令 \(\delta=p-q,\ m=p+q,\ \beta=\sqrt{p/q},\ X=e^{-|b|}\)，则
\[
\begin{aligned}
 I&=2\Big[(C+pm)\frac{\ln(p/q)}{\delta}-2p\Big],\\
 J&=|b|I+4\left[(C+pm)
    \frac{\operatorname{Li}_2(-X/\beta)-\operatorname{Li}_2(-X\beta)}{\delta}
    -p\log\left((1+X/\beta)(1+X\beta)\right)\right].
\end{aligned}
\]
证明时先用偶性保留 \(v>|b|\) 的带权尾，置 \(w=e^{-v}\)，\(h\) 的分母分成两个线性因子，\(h^2\) 可由固定 \(pq\) 时对 \(m\) 求负导数得到。\(\delta=0\) 是可去奇点。[数值程序](../src/v20np5fa_joint.py)在 \(|\delta/m|<0.01\) 时按 \(\operatorname{artanh}(\delta/m)\) 的偶次幂直接算。



在下列式子中令 \(\lambda=|1+\sqrt x e^{i\phi}|^2\)。第 1、3 片取 \((p,q)=(x,\lambda)\)，第 4、5 片取 \((1/x,\lambda/x)\)。\(b\) 依次为 \(\frac12\ln(x/\lambda),-\frac12\ln(x\lambda),-\frac12\ln\lambda,-\frac12\ln\lambda\)。这四片的 \(F(v)\) 不含 \(y\)，直接双差为零。只有 \(y=0\) 的界变动贡献
\[
 D I,\quad D[(L_0+\ln x-D)I-2J]
\]
两项，对应单极和常数。其中第 1、4 片 \(D=\Lambda(x)\)，第 3、5 片 \(D=\Lambda(x)-\ln\lambda\)。第 2 片令 \(w=xy,\ \xi=\ln(x/y)/2,\ \lambda_w=|1+\sqrt w e^{i\phi}|^2\)，则
\(p=w,q=\lambda_w,\ b=\ln(\alpha_i/\alpha_j)+\xi-\frac12\ln\lambda_w\)。
两个角面上均有 \(F=0\)，直接积分
\[
 I,\qquad (L_0+\ln w)I-2J
\]
并用 \(d\log w\,d\xi\)，\(|\xi|<-\frac12\ln w\)。每个相邻软对取一次，共同能标的斜率为 4，故各片都乘 \(V(t)/4\)。

记硬三体树的开角积分为 \(L_{\rm tree}\)。两种相邻软对的单极总和为 \(L_{\rm tree}J_{14}/2\)，其中
\[
 J_{14}=\int_0^1 d\log x\int_0^{2\pi}\frac{d\phi}{2\pi}
 \left[(2\Lambda(x)-\ln\lambda)\{I(x,\lambda)+I(1/x,\lambda/x)\}
       -\ln x\,I(x,\lambda)\right].
\]

### 单极的一维复核

用 \(\ln(p/q)/(p-q)=\int_0^1 [p(1-w)+qw]^{-1}dw\)。方位平均 \((A+B\cos\phi)^{-1}\) 得 \(1/\sqrt{A^2-B^2}\)，若多乘 \(\ln\lambda\)，还乘 \(2\ln(1-\sqrt x B/(A+\sqrt{A^2-B^2}))\)。记对数内的减数为 \(u\)，两部分的 \(w\) 代换分别为 \(xu/(x-u+u^2)\)、\(u/(x(1-u)+u^2)\)，且都满足 \(0<u<x\)。令
\[
 \begin{aligned}
 a(x)&=(1-4x+2x^2)\frac{2\operatorname{artanh}\sqrt{1-4x}}{\sqrt{1-4x}}
       +(1-x)\ln x-2x,\\
 b(x)&=(x-4+2/x)\frac{4\arctan\sqrt{x/(4-x)}}{\sqrt{x(4-x)}}-2/x,\\
 c&=x(1-x),\\
 f(x)&=(1-x)(2-1/x-1/x^2+2/x^3)
       +(8-4c-3/x-2/(1-x))\ln x\\
 &\hspace{1cm}+(1/x+2/(1-x)+4/x^2+2(1-x)/x^4-4+2c)\ln(1-c).
 \end{aligned}
\]
\(x>1/4\) 时把 \(\operatorname{artanh}(i t)/(i t)\) 写作 \(\arctan(t)/t\)。直接积分得
\[
 J_{14}=-2+\int_0^1 \left\{
  \frac{2}{x}\big[2\Lambda(x)(a(x)+b(x))-\ln x\,a(x)\big]
  -4\ln(1-x)f(x)\right\}\,dx.
\]
前置常数很重要。对带 \(\ln\lambda\) 的部分，在 \(0<u<x<1\) 交换次序前先从内核扣去 \(1/x-2u/x^2\)。该项按 \(u\) 先积严格为零，按 \(d\log x\) 先积再积 \(du\) 得 \(-1/2\)。扣除后两次积分绝对可积，乘原来的 \(-4\) 才得到式中的 \(-2\)。



### 数值比较

[一维程序](../results/v20np5fa_joint1d.json)得到两个积分 \(-12.31667286956835\) 和 \(0.05406527842742\)，加上交换补项以后
\(J_{14}=-14.26260759114094\)。[直接二维](../results/v20np5fa_joint_0.5.json)分别用 64、128 阶，得 \(-14.2626075907,-14.2626075918\)。继续在半角对能量和角比求积，\(K_{14}\) 的单极及常数在 [32、28](../results/v20np5fa_joint14_0.5_32_28.json) 和 [40、40](../results/v20np5fa_joint14_0.5_40_40.json) 两档依次为
\[
 (-25.9478293,458.8553003),\qquad (-25.9478225,458.8553150).
\]
在[独立双软抽样](../results/v20np5fa_joint_mc_0.5_12_79110.json)中保留原来的能量比、相对方位及各角差，五个 4096 点乱序块给
\((-26.021\pm0.273,461.39\pm12.46)\)。
同批 \(K_{12}\) 为 \((-12.062\pm0.322,79.62\pm4.80)\)，解析投影为 \((-11.915,77.515)\)。单极 \(J_{14}\) 对径向图的正缩放无关，常数必须按同一图比较。

## 3. 主图的两能量端点

主表保留原来的能标 \(E_i=2\alpha_i r_i/[(1-r_i)\Omega_i]\)，故上面的 \(L_0\) 须加上 \(G=2\ln(2/\Omega_i)+2\ln(2/\Omega_j)\)。此时直接双差不为零。以 \(G_{00},G_{x0},G_{0y},G_{xy}\) 作容斥，记为 \(\Delta G=G_{xy}-G_{x0}-G_{0y}+G_{00}\)。记两角斜率为 \(a_x,a_y\)。主图的 \(K_{12}\) 须在第 1 节的 \(U,W\) 上分别增加
\[
 \int\Delta G,\quad
 \int\left[(a_x\ln x+a_y\ln y)\Delta G+\tfrac12\Delta(G^2)\right]
\]
及各改界面上
\[
 \langle DG_f\rangle,\quad
 \langle D[(b\log u-aD/2)G_f+G_f^2/2]\rangle .
\]
前两积分是两个角径对数积分和两个整周方位平均。后两项的 \(G_f\) 置相应面角为零。

每个列模写作 \(\Omega=P|1+\lambda e^{i\psi}|^2\)，\(P>0,|\lambda|<1\)。则 \(\overline{\ln\Omega}=\ln P\)，同一 \(\psi\) 下两列对数的协方差为
\(2\Re\operatorname{Li}_2(\lambda_i\bar\lambda_j)\)。对独立方向的两列取协方差为零。这样只留两角径和至多一个相对方位。[程序](../src/v20np5fa_dlog.py)在 42 阶给三个角的单极与常数
\[
 (-20.6917553,612.216189),\qquad
 (-16.8038482,419.728980),\qquad
 (-25.5106568,569.414113).
\]
这些独立投影用于检验积分，主表中没有把它们与已抽样的端点再次相加。

