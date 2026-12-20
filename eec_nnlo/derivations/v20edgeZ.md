# 夸克喷注 \(K_{3q;4}\) 中的 \(D_{12}/D_{23}\) 积分

采用[正射线递推式 (1)](v20jetray.md)。记所求标量为 \(\mathcal Z\)，输入为 \(I=(7,13,15),\ J=(7),\ X=(0,1,0,1),\ m=(0,0,1,0,-1)\)，分子系数为 1，未乘任何色权或额外 b 幂。取 \(b=-\epsilon,\ h=1+b\)，已含式 (1) 的整体因子。结果为

\[
\begin{aligned}
 [b^{-2}]\mathcal Z&=\frac56\pi^2-\frac{74}{9},\\
 [b^{-1}]\mathcal Z&=\frac{33467}{162}-\frac{475}{54}\pi^2-\frac{299}{3}\zeta(3),\\
 [b^0]\mathcal Z&=-\frac{13425371}{3888}+\frac{35095}{324}\pi^2
          +\frac{3493}{3}\zeta(3)+\frac{1213}{120}\pi^4.
\end{aligned}
\]

更高负幂全为零。[系数表](../results/v20edgeZ.json) 给出 35 位十进制值及射线检查。三个系数约为 \(0.002448112018910,\ -0.03454956769843,\ 0.2657969461844\)。这是一条标量输入，必须按原始迹中的分子及重数与其它项合并。

## 带源角积分

记四个分数为 \(x,y,r,s>0\)，横向点为 \(0,e,u,v\)，其中 \(e^2=1\)。三种质量及外分母为
\(W=Q_{0123},\,A=Q_{012},\,T=Q_{023},\,L=x+y+r\)。引入 \(\xi D_{12}\) 后有

\[
 \frac{D_{12}}{WAT}
 =-\partial_\xi\int_0^\infty da\,dt\,
 (W+aA+tT+\xi D_{12})^{-2}\bigg|_{\xi=0}.
\]

等式按先求导后积分理解，原始二次幂的双参数原函数可有与源无关的发散项。换 \(w=v-u\)，括号内的二次型为

\[
 G u^2+2C\,u\cdot w+D w^2-2J\,e\cdot u-2sy\,e\cdot w+M,
\]
\[
\begin{gathered}
 C=s[(1+t)x+y],\qquad G=(r+s)[(1+t)x+y]+ar(x+y)+\xi,\\
 J=y[(1+a)r+s]+\xi,\quad M=J+(1+a)xy,\quad D=C+(1+t)sr .
\end{gathered}
\]

定义
\[
 P=GM-J^2,\quad E=GD-C^2,\quad B=CJ-syG,\quad F=(EP-B^2)/G,
 \qquad \lambda=B^2/(EP).
\]
先做 u 的平移高斯积分，剩下的精度、线性源和常数为 \(E/G,B/G,P/G\)。在 w 上带 \(1/w^2\) 作径向积分，角幂展开给 \({}_1F_1(b;1+b;\sigma B^2/(GE))\)，\(\sigma\) 是总 Schwinger 参数。积去 \(\sigma\) 得到 \(\Gamma(1-2b)\)。将两角测度中的 \(\Gamma(h)^2\) 及此 Gamma 因子提到外面，余下负源导数作用在

\[
 G^{-2b}E^{-b}P^{-1+2b}\Phi(\lambda)
 =G^{-3b}P^{-1+3b}F^{-b}\mathcal H(\lambda),\qquad
 \Phi=\frac{{}_2F_1(1-2b,b;1+b;\lambda)}{b},\quad
 \mathcal H=(1-\lambda)^b\Phi .
\]

初始角积分可取 \(0<b<1/2\)。正分数、正参数和非负源下 \(0\le\lambda<1\)，两种高斯行列式均严格为正。下文在充分小的正 b 先对带源导数的积分做变换，再延拓到零点附近。

## 为什么常数项只需 \(\mathcal H=1/b\)

令 \(\eta=\lambda/(1-\lambda)=B^2/(GF)\)。在 \(\Phi\) 的 Euler 积分中作 \(v=(1-\lambda)u/(1-\lambda u)\)，得到

\[
 \mathcal H=\int_0^1v^{b-1}(1+\eta v)^{-3b}\,dv.
\]
因此在 \(b>0\) 时，
\[
 |\mathcal H-1/b|\le3b\!\int_0^1\!\frac{\log(1+\eta v)}{v}\,dv,\qquad
 |\partial_\xi\mathcal H|\le3b\,|\partial_\xi\log\eta|\,\log(1+\eta).
\]
右边除去源导数后，在 \(\eta\to0\) 有 \(O(b\eta)\) 抑制，在无穷远至多增长两个对数。对任意小的 \(\delta>0\)，当 \(|b|\le\delta\) 时，减去 \(1/b\) 的积分和源导数均可用同样的 \(\min(1,\eta)\) 乘 \((1+\eta)^{4\delta}\) 及至多两个对数估计。可在 \(\eta>1\) 时于 \(v=1/\eta\) 拆分验证。故判断能否省去余项的关键是检查所有同时缩放的边界。

[射线程序](../src/v20edgeZ.py) 在 \(y=1\) 的定标下，取 \(x,r,s,a,t\) 的对数测度。对 \(\Sigma=x+y+r+s,L\) 及正多项式 \(G,P,E,B,F\) 和它们在零源的一次导数取共同 Newton 扇。记某射线的最小单项式次数为 \(\nu\)，\(p_Q=\nu(Q')-\nu(Q)\)，撇号为 \(\partial_\xi|_0\)。无源导数时的常数幂、b 斜率和 \(\lambda\) 的次数为

\[
 \begin{aligned}
 m&=\nu(x^3y^4r^2s^3at)-5\nu(\Sigma)-\nu(L)-\nu(P),\\
 n&=2\nu(xyrs)-8\nu(\Sigma)-3\nu(G)+3\nu(P)-\nu(F),\\
 l&=2\nu(B)-\nu(E)-\nu(P)
 =\max(0,2\nu(B)-\nu(G)-\nu(F)).
 \end{aligned}
\]

对保留的 \(1/b\) 项须检查 \(m+\min_{Q=G,P,F}p_Q\)。21 条射线只有 \((0,0,0,0,-1)\) 的这个数为零，它是 \(t\to\infty\)，且 \(n=2,\ l=1\)。对余项检查更强的下界 \(m+l+\min_{Q=G,P,F,E,B}p_Q\)，21 条全部至少为 1。因扇有限，可把 \(\delta\) 取得足够小，使上述附加斜率仍有正余量。这个检验覆盖 \(\lambda\to1\) 及各分数与 \(t\) 同时趋向边界的情况。由此余项积分从 \(O(b)\) 才开始，不能改变所求三行。

## 显式处理唯一的参数极点

设
\[
 R=r+s,\quad V=x+r,\quad U=V+s,\quad H=(1+a)r+s,\quad
 K=(1+a)V+s,\quad Z=(1+a)L+s .
\]
零源时
\[
 \begin{aligned}
 G&=(x+y)H+t\,xR,\qquad B=ar s txy,\\
 P&=P_0+tP_1=xy(HZ+tRK),\\
 F&=rsxy(Z+tU)(Z+tK).
 \end{aligned}
\]
保留源时 \(P,G\) 仍为一次，\(F\) 为二次。令 \(G_1,F_2\) 分别为最高次系数，\(-w_i\) 是 G 和 F 的三个根，重数权 \(\tau_i=(3,1,1)\)。置 \(T_0=P_0/P_1,\ \rho_i=w_i/T_0\)，沿 \(t=T_0(1/u-1)\) 积分。以 \(C=P_1^3/(G_1^3 F_2T_0^2)\) 记端点尺度，得

\[
 \begin{aligned}
 \int_0^\infty G^{-3b}P^{-1+3b}F^{-b}\,dt
 &=\frac{C^b}{P_1}\int_0^1 u^{2b-1}
   \prod_i[1+(\rho_i-1)u]^{-\tau_i b}\,du\\
 &=\frac{C^b}{P_1}\left(\frac1{2b}
      +b\sum_i\tau_i\operatorname{Li}_2(1-\rho_i)+O(b^2)\right).
 \end{aligned}
\]
外面仍有 \(-\partial_\xi/b\)。这里 \(F\) 的根只需零源值及一次变化。对正 \(a,x,r\) 两个根不同，可先逐点隐式求导，再用下述积分界延至边界。

令
\[
 \alpha=(\log P_1)'=\frac1{yK},\quad
 J_*=(\log T_0)'=\frac{x(1+a)^2}{HKZ},\quad
 \psi=(\log C)'=2\alpha-2J_*.
\]
[多项式核验](../src/v20edgeZ_checks.py) 对下表逐行清除分母并验等。记 \(d_i=\rho_i'/(1-\rho_i)\)。

|根|\(\rho_i\)|\((\log w_i)'\)|\(d_i\)|
|---|---|---|---|
|G|\((x+y)K/(xZ)\)|\(1/[(x+y)H]\)|\(-[Z+(1+a)x]/(yHZ)\)|
|F 的 U 根|\(RK/(UH)\)|\(x/(rVZ)\)|\(-R[H+(1+a)V]/(arVHZ)\)|
|F 的 K 根|\(R/H\)|\(s/(VKZ)\)|\(-R[(1+a)x-s]/(arVHZ)\)|

显式的 \(1/a\) 始终与 \(\log\rho_i\) 配对。为核验余下分数积分与展开可交换，在 \(s=1\) 下对
\(\Sigma,L,U,V,H,K,Z,R,x+y,1+a\) 取共同正扇。对数测度下的有理权为
\[
 M_*=\frac{x^2y^3r^2s^3 a}{\Sigma^5 L R K}.
\]
14 条射线上，\(M_*\) 乘 \(\alpha,J_*\) 或上表三项 \((\log w_i)'\) 的次数均至少为 1。对 \(t\) 端点扣除后的 u 积分，\(\rho_i\) 的导数乘
\(u\rho_i/(1-u+u\rho_i)\le\min(1,u\max(1,\rho_i))\)。
这个界可换成任意小正幂 \([u\max(1,\rho_i)]^\delta\)，并把 b 邻域取到比 \(\delta\) 更小。类似地，扣除零点的对数项只额外引入有限次对数及任意小的正负幂。因此内层展开和一次源导数的余项在四个外变量上一致可积。

## 四条正射线的精确计算

将分数测度的 b 次幂合入 C，记
\[
 \mathcal C=\frac{(xyrs)^2}{\Sigma^8}C
  =\frac{xy^4rsR^2K^4}{UH^2 Z^2\Sigma^8}.
\]
用 \(s=1\) 求四个正变量的常规积分，则
\[
 \begin{aligned}
 \mathcal Z=&\frac{8e^{-3\gamma_E b}\Gamma(1-2b)}
 {b^2(1+b)\Gamma(1+b)}
 \int_{(0,\infty)^4}\frac{xy^2rs^2\, da\,dy\,dx\,dr}{\Sigma^5 L R K}\,
 \mathcal C^b\\
 &\quad\times\left[\frac{\alpha-b\psi}{2}+
 b^2\sum_i\tau_i\{\alpha\operatorname{Li}_2(1-\rho_i)-d_i\log\rho_i\}\right]+O(b).
 \end{aligned}
\]

[精确程序](../src/v20edgeZ_period.py) 用七个分量 \(\mathcal C^b(1,b\log\rho_i,b^2\operatorname{Li}_2(1-\rho_i))\)。对角连接是 \(d\log\mathcal C\)，两层非对角连接分别为 \(d\log\rho_i,-d\log|1-\rho_i|\)。按 \(a,y,x,r\) 依次取切向零值，\(\rho_i\to1\)，基列为 \((1,0,\dots,0)^T\)。[每条射线](v20jetray.md) 带一个 b，以六阶递推四条射线即可读出内积分到二阶。各层秩为 31、93、186、8，最前四阶系数严格为零。最后乘 \(8b^{-2}[1-b+(1+\pi^2/4)b^2]\)。

## 复核与复算

[独立计算记录](../results/v20edgeZ_check.json) 分开检验了三个环节。

1. 用 \(D_{23}^{-1}\) 的额外 Schwinger 参数直接构造图拉普拉斯行列式和 \(D_{12}\) 的一阶源导数。五个含 \(t=0\) 的有限 b 构型与超几何角核的相对差均低于 \(3.33\cdot10^{-13}\)。
2. 换为 \(r=1\) 定标，沿 \(a,y,x,s\) 积分，以另一套分部积分递推重算。三行精确表达式逐项相同，两个计算共用规范方程的切向传输。
3. 直接取 \(\Sigma=1\)，写 \(x=mw,r=m(1-w),y=(1-m)v,s=(1-m)(1-v)\)，\(a=Uz/[m(1-z)]\)。则 \(da/K^2=dz/(mU)\)。对四个单位变量作幂变换和 Gauss 求积，三次幂、每轴 48 点所得三个系数与解析式的最大绝对差为 \(2.78\cdot10^{-15}\)。这一差值只核对外积分求值，不作为解析误差界。

在项目目录运行下列命令。第一条重建精确表，第二条生成独立核验记录。已有记录时可直接运行末条测试。

~~~powershell
$env:PYTHONPATH="$PWD\build\lib;$PWD\src"
$env:OMP_NUM_THREADS=1
$env:OPENBLAS_NUM_THREADS=1
$env:PYTHONUTF8=1
python src/v20edgeZ.py
python src/v20edgeZ_checks.py
python tests/v20edgeZ_test.py
~~~
