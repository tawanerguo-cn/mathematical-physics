# FAf 指数单软反项的四维开角解

本节只算 \(C_F C_A T_F n_f\) 的四夸克树乘单胶子指数软流。沿用 [Born 归一](conventions.md)，提出 \((\alpha_s/(2\pi))^3 C_F C_A T_F n_f\)，每单位 \(z\) 的异腿无序对权 \(x_i x_j/2\)，\(0<z<1\)。以 [v19 的硬系延拓](v19soft.md) 令四体硬质量 \(H_4=1\)。记初级腿为 1、2，次级腿为 3、4，
\[
 K=p_3+p_4,\quad h_{ij}=2p_i\cdot p_j,\quad A_i=2K\cdot p_i,\quad
 A=A_1,\ B=A_2,\ S=h_{12},\ u=h_{34}=A_3=A_4 .
\]
未归一化时所有边和内积均除以 \(H_4\)。调节权为 \(u^\nu(2K\cdot g)^\delta\)。先在四维取 \(\delta^{-1},\delta^0\)，再取 \(\nu^{-3},\ldots,\nu^0\)。该顺序的有限部须与使用相同调节和延拓的余项重组，不能直接加入已含软积分的 CDR 结果。

## 1 单胶子积分

设 \(c_{12}=c_{34}=-1\)，其余四条边的系数为 \(1/2\)，故 \(\sum_{j\ne i}c_{ij}=0\)。每对的辐射核为
\[
 \frac{h_{ij}}{h_{ig}h_{jg}}\exp[-c(h_{ig}+h_{jg})/h_{ij}],\qquad c=e^{-\gamma_E}.
\]
将这个核按 [v19 软测度](v19soft.md) 积出，记 \(\rho_{ij}=u h_{ij}/(A_i A_j)\in[0,1]\)。答案为
\[
 \boxed{\displaystyle \mathcal E=\sum_{i<j}c_{ij}
 \left[\frac{2\ln h_{ij}}{\delta}+\ln h_{ij}\ln(A_i A_j)
       +\tfrac12\ln^2(A_i/A_j)-\operatorname{Li}_2(1-\rho_{ij})\right]+O(\delta).}
\]
逐对的角端点发散。为固定各对之间的相对截断，先用共同辅助维数 \(4+2b\)，在固定正 \(\delta\) 下令 \(b\to0\)。取 \(g=r[t p_i+(1-t)p_j]+g_\perp\)，则 \(2K\cdot g=r F\)，
\[
 F=tA_i+(1-t)A_j+
   2\sqrt{t(1-t)A_iA_j(1-\rho_{ij})}\cos\phi.
\]
径向因子为 \(k(b) h_{ij}^b c^{-\delta-2b}\Gamma(\delta+2b)\)，其中 \(k(0)=1\)。在角积分中从 \(\langle F^\delta\rangle_b\) 减去 \(tA_i^\delta+(1-t)A_j^\delta\)，余项乘 \([t(1-t)]^{b-1}\) 可令 \(b=0\)。减项的积分是 \((A_i^\delta+A_j^\delta)B(b,1+b)\)。色和消去 \(1/b\) 及所有与边无关的因子的一阶修正，留下 \(\ln h_{ij}(A_i^\delta+A_j^\delta)\)。若先逐对丢弃端点，就会漏掉这一项。

余项在 \(\delta=0\) 为零。取其导数得到
\[
 I(w)=\int_0^1\frac{\langle \ln F\rangle-t\ln A_i-(1-t)\ln A_j}{t(1-t)}\,dt,
 \qquad w=1-\rho_{ij}.
\]
在 \(w=0\) 对 \(\ln(A_i/A_j)\) 求导得到 \(\ln(A_i/A_j)\)，故 \(I(0)=\ln^2(A_i/A_j)/2\)。一般的 w 下取 \(x=tA_i/[(1-t)A_j]\)，用 \(\langle1/(a+b\cos\phi)\rangle=1/\sqrt{a^2-b^2}\) 得
\[
 wI'(w)=\tfrac12\int_0^\infty\frac{dx}{x}
 \left[1-\frac{1+x}{\sqrt{(1+x)^2-4wx}}\right]=\ln(1-w).
\]
最后一步对 w 求导后作 \(v=(x-1)/(x+1)\) 即可。因此 \(I=I(0)-\operatorname{Li}_2(w)\)。由于 \(c^{-\delta}\Gamma(\delta)=1/\delta+O(\delta)\)，常数项没有额外的欧拉常数。

另可在 K 静系独立核对。令 \(x_i=(1-\cos\theta_{ig})/2,\ \omega=2K\cdot g\)。辐射核连测度为
\[
 \omega^{\delta-1}d\omega\,\frac{d\Omega}{4\pi}
 \frac{\rho_{ij}}{x_i x_j}
 \exp\left[-c\omega(x_i/A_j+x_j/A_i)/\rho_{ij}\right].
\]
把 \(1/(x_i x_j)\) 写成 \((1/x_i+1/x_j)/(x_i+x_j)\)。固定方向 i，从其 \(dx_i/x_i\) 的两个系数中减去 \(1,\ln A_i\)，这些项由色和精确消去。在 \(x_i=x\) 固定时 \(x_j=\rho+(1-2\rho)x-2\sqrt{x(1-x)\rho(1-\rho)}\cos\phi\)。[独立检查](../tests/v20nasoft_check.py) 用 Poisson 核积出方位，再对 x 直接求积。

## 2 四体树与对数矩

记 \(\xi_i=h_{i3}/A_i\)（\(i=1,2\)），\(X_i=\ln[\xi_i(1-\xi_i)]\)，\(Y_i=\ln\xi_i\ln(1-\xi_i)\)，并写
\[
 a=\ln A,\quad b'=\ln B,\quad s=\ln S,\quad L=\ln u,\quad \rho=uS/(AB).
\]
对跨线的两条边使用二对数反射，得到
\[
 \begin{aligned}
 \mathcal E_{-1}&=-2L+2(a+b'-s)+X_1+X_2,\\
 \mathcal E_{0}&=-L^2+a^2+ab'+b'^2-s(a+b')+\operatorname{Li}_2(1-\rho)-\zeta_2\\
 &\qquad+\tfrac12[(a+L)X_1+(b'+L)X_2+Y_1+Y_2].
 \end{aligned}
\]
沿用 [四夸克树](v4b.md) 的 \(D_q\)。令 \(H=u D_q=B_*/8,\ D_i=2h_{i3}-A_i,\ p=A+u,\ q'=B+u\)。由 [Born 张量](../src/v20ab_kernel.py) 可得
\[
 H=\frac{\tfrac12(p+q')^2(1-u/(p q'))+(2+u)S+u-p q'+\tfrac12(D_1^2+D_2^2)}
         {p q'}
 -\frac{1}{2u}\left(\frac{D_1}p-\frac{D_2}{q'}\right)^2 .
\]
实现中先将最后一个差除以 \(\sqrt u\) 解析约分。各投影只需 \(H\) 和它乘 \(X_i,Y_i\) 的矩。下文的 \(F_j\) 均指两行 \(\mathcal E_{-1},\mathcal E_0\) 各自乘树、测量、Jacobian 后的 \(L^j\) 系数。

### PP

取 \(x=2E_1,\ u=(1-x)h,\ y=(1-x)(1-h)/(1-zx)\)，\(S=zxy,\ A=x-S,\ B=y-S\)。以 \(dx\,dh/h\) 积分，测量因子为 \((xy)^2/[2(1-zx)]\)。未测方向的球面均值为
\[
 \bar H=\tfrac23 xy\left[(1-z)(p^{-2}+q'^{-2})+\frac{2z(1+u)}{p q'}\right].
\]
以初级腿 i 为极轴记 \(H_i^\parallel\) 为 \(D_i=A_i,\ D_{3-i}=A_{3-i}(1-2\rho)\) 的取值。固定 \(\xi_i\) 的方位平均等于
\[
 H_i^\parallel(2\xi_i-1)^2+\tfrac12(3\bar H-H_i^\parallel)[1-(2\xi_i-1)^2] .
\]
对均匀 \(\xi_i\) 取矩，得到
\[
 \langle H X_i\rangle=-(5\bar H+H_i^\parallel)/3,\qquad
 \langle H Y_i\rangle=(37/18-\zeta_2)\bar H-H_i^\parallel/18 .
\]

### PS 和 SS 共用的圆周投影

在每个圆周上 \(\xi=f+g\cos\phi\)，置
\[
 D=\sqrt{f^2-g^2},\quad E=\sqrt{(1-f)^2-g^2},\quad
 r=-g/(f+D),\quad t=g/(1-f+E),\quad
 P=\ln[(f+D)/2],\quad Q=\ln[(1-f+E)/2].
\]
对实偶函数用 \(Z_n=\langle Z\cos(n\phi)\rangle\)。直接将两个对数的 Fourier 级数相乘，
\[
 \begin{aligned}
 X_0&=P+Q,\quad Y_0=PQ+2\operatorname{Li}_2(rt),\\
 X_n&=-(r^n+t^n)/n,\\
 Y_n&=-(P t^n+Q r^n)/n+
       \sum_{k=1}^{n-1}\frac{r^k t^{n-k}}{k(n-k)}+(r^n+t^n)G_n(rt),\\
 G_n(v)&=\sum_{j=1}^\infty\frac{v^j}{j(j+n)}
   =\frac{(1-v^n)\ln(1-v)+\sum_{j=1}^n v^j/j}{n v^n}.
 \end{aligned}
\]
当 \(v=0\) 取 \(G_n(0)=0\)。角因子 \(P_*(\cos\phi)=\sum c_k\cos^k\phi\) 为至多四次多项式，因此
\[
 \langle P_* Z\rangle = P_{*,0}Z_0+2\sum_{n=1}^{\deg P_*}P_{*,n}Z_n,\qquad
 P_{*,n}=\sum_{k=n,n+2,\ldots} c_k 2^{-k}\binom{k}{(k-n)/2}.
\]
对数触零时按连续极限取值。程序将 \(D,E\) 化为有理函数的绝对值，并按符号改变的位置切开积分区间。浮点计算中 \(|v|<0.15\) 时用 18 项小量级数，余项至多 \(0.15^{19}/[19^2(1-0.15)]\)。

### PS

使用 [混合角圆周](v20ab_hps.md) 的 \((w,v,t)\)。以下 \(A_*,B_*,C_*\) 为几何量。置 \(e=1-z\)，
\[
 \begin{gathered}
 h=e w+z v,\quad q=ew/h,\quad U=q(1-q)/(ez),\quad
 M=\min(e/q,z/(1-q)),\quad g=wv=U h^2,\quad 0<h<M,\\
 A_*=w+z(1-w)(1-v),\quad B_*=1-A_*,\quad C_*=A_*-g,\quad D=1-tA_*,\\
 S=(1-t)(1-tg),\ u=t^2g,\ x=S/D,\quad
 \beta=[B_*(1-t^2g)+(1-t)^2g]/D,\quad A=txA_*,\quad B=t\beta,\\
 Y=U[z(1+g)+(1-2z)A_*],\quad Z=2U\sqrt{ze B_* C_*},\quad
 y=t(Y+Z\cos\phi),\\
 \xi_1=zxy/A,\qquad \xi_2=[(1-zx)y-u]/B .
 \end{gathered}
\]
圆周投影用 \(P_*=H(y/t)^2\)。把四个 PS 对一起计入后，\(dq\,dt\,dh/h\) 的因子为
\[
 \frac{2t^2(1-g)S^2}{q(1-q)D^3}.
\]
这是将混合角 Jacobian 乘 \(dw\,dv=h\,dq\,dh/(ez)\) 的结果。自旋平方中用去掉表观奇点的式子
\[
 \frac{D_1/p-D_2/q'}{\sqrt u}=
 \frac{ 2[x(1-2q)/\sqrt U-t\sqrt g](Y+Z\cos\phi)/t+(1+g)\sqrt g}
      {(xA_*+tg)(\beta+tg)} .
\]
这使 \(h=0\) 的代入只剩定角的普通函数。取 \(k=A_*(2q-1)+zUh\)，两个圆的判别根 \(D_i^{\rm circ},E_i^{\rm circ}\) 为
\[
 \begin{aligned}
 D_1^{\rm circ}&=zUh/A_*, &E_1^{\rm circ}&=|k|/A_*,\\
 D_2^{\rm circ}&=Uh|-k h t^2+2A_*et-e|/(D\beta),&
 E_2^{\rm circ}&=\frac{|z(B_*+g-gt)^2-eB_*C_*|}{h D\beta}.
 \end{aligned}
\]
末式分子先按 h 展开约去一次幂。程序在 \(q=1/2,e\) 分段，沿 h 切开 \(k=0\) 和第二个圆的根抵达 \(t=0,1\) 的位置。t 的两条内部边界为 \(e/(e A_*+\sqrt{ezB_* C_*})\) 和 \((B_*+g-\sqrt{eB_*C_*/z})/g\)。用它们在单位区间中的部分即可。

### SS

沿用 [次级角测量](v20ab_hss.md)。取
\[
 \begin{gathered}
 0<X<1/(1+\sqrt{1-z}),\quad Y=(1-X)/(1-zX),\quad g=zXY,\quad d=1-g,\quad 0<r<1/2,\\
 s_*=1-t,\quad R=1-tg,\quad S=s_* R,\quad u=t^2g,\quad c=(X-Y)/d,\\
 r_1=r,\quad r_2=1-r,\quad J_i=g s_*+d r_i,\quad
 N_i=r_i(R+g s_*)-g s_*,\quad A_i=t J_i,\\
 V=2\sqrt{gS r(1-r)(1-c^2)},\qquad D_i=t[c N_i+(-1)^{i+1}V\cos\phi].
 \end{gathered}
\]
圆周多项式为 \(P_*=H\)，两个判别根是 \(|c\pm N_i/J_i|/2\)，分区只需解关于 r 的一次方程。在 \(dX\,dt\,dr\) 下的系数为 \(2t^3 XY d/[z(1-zX)]\)。这里可以直接取 \(\nu=0\)。

## 3 质量 Laurent 系数及可求和表示

PP 和 PS 均为 \(dh/h\)，分别有 \(u=u_{\max}(h/M)^m\)，其中 PP 的 \(M=1,\ m=1,\ u_{\max}=1-x\)，PS 的 \(M=\min(e/q,z/(1-q)),\ m=2,\ u_{\max}=t^2 U M^2\)。令 \(\ell=\ln u_{\max}\)，积分内层得到
\[
 \begin{split}
 [\nu^{-3},\nu^{-2},\nu^{-1},\nu^0]&=
 \frac1m\left(2F_2(0),-F_1(0),F_0(0),
        \ell F_0(0)+\tfrac{\ell^2}{2}F_1(0)+\tfrac{\ell^3}{3}F_2(0)\right)\\
 &\quad+\left(0,0,0,\int_0^M\frac{dh}{h}\sum_{j=0}^2[F_j(h)-F_j(0)]L^j\right).
 \end{split}
\]
这可由 \(\partial_\nu^j[e^{\nu\ell}/(m\nu)]\) 直接验证。若交错提取调节量，不能沿用这个式子。

为说明 [实现](../src/v20nasoft.py) 所用有限和的收敛性，固定 \(0<z<1\)。以下所有界都允许依赖 z。以 \(P\) 表示各单位变量及其补量的对数绝对值加 1 的有限次幂。先以 \(h/M\) 作单位径向变量。

* 树的正性和显式平方项给 \(0\le H\le C/(p q')\)。PP 测量乘回后至多 \(Cxy\)，在 \(h<1/2\) 用 \(p\gtrsim x+h,\ q'=1-x\) 和极轴自旋式，对 h 求导有界至多 P。对数项中 \(A\asymp x,\ B\asymp1-x,\ \rho\asymp h\)。SS 的 \(p q'\gtrsim t^2(X+r)\)，测量后至多 \(Ct X/(X+r)\)。SS 的 \((1\pm c N_i/J_i)/2\gtrsim X\)，因而角矩至多增长 P。
* PS 在小 h 下记 \(s_*=1-t,\ f=q(1-q),\ \alpha=p/t,\ \sigma=q'/t\)。有 \(D,\sigma,A_*,B_*,C_*\asymp1,\ \alpha\asymp s_*+fh^2,\ |\partial_h\alpha|\lesssim s_*+fh\)，且 \(Y,Z\) 及其 h 导数均为 \(O(f)\)。角矩中两条 \(\xi_i\) 的中心和振幅与 f 同阶，补量的中心有正下界。上述判别根式给出角矩及其分段一阶 h 导数的 P 界。对树的非自旋项，乘上全测度和 \((y/t)^2\) 后，用 \(s_*^2 f/\alpha\) 和 \(s_*^2 f^2 h^2/\alpha^2\) 逐项估计，求导仍有界。自旋项的额外分子在提出 \(\sqrt f\) 后为 \(O(s_*+h)\)，导数有界，故其导数由
\[
 C f^2\frac{s_*^2}{\alpha^2}
 \left[(s_*+h)+(s_*+h)^2\frac{s_*+fh}{\alpha}\right]
\]
控制，也有界。因此两种投影在扣面后除以 h 至多对数增长。
* 在 \(h/M\) 离开零时，\(g\asymp f,\ D\asymp s_*+B_*\)。乘上 PS 测度后，树至多 \(C f s_*^2/(D^3\alpha\sigma)\)。若 \(B_*\) 有下界，则 \(\alpha\gtrsim g,\ \sigma\gtrsim1\)。若 \(B_*\) 足够小，则 \(w\) 接近 1，\(A_*\) 有下界。此时 \(g\) 有下界就有 \(\alpha,\sigma\gtrsim 1\)，否则 \(C_*\gtrsim1,\ \alpha\gtrsim s_*/D,\ \sigma\gtrsim s_* g/D\)。合并可得界 \(C/D\)。两个圆的振幅至少是常数乘 \(f\sqrt{B_* C_*}\)，故对数矩仍至多 P。利用 \(B_*\ge e(1-h/M)\)，总被积函数可用 \(C P/(s_*+1-h/M)\) 控制。

各区间线性缩放前取 \(\Phi_d(v)=v^d/[v^d+(1-v)^d]\)，\(d>2\)。任意子区间上的 \(x=a+(b-a)\Phi_d(v)\) 有 \(dx/dv\le C_d[x(1-x)]^{1-1/d}\)，该界与动态切点无关。由 \(s_*+1-h/M\ge2\sqrt{s_*(1-h/M)}\)，所有边界乘 Jacobian 后都有连续的零延拓。退化区间用长度为零的项补齐。切点排序保持连续，绝对值触零处的圆周矩本身也连续。

现在在每个单位轴取移位 Legendre 多项式的 n 个根，插值后用多项式矩逐项精确积分，所有区块之和记 \(Q_n\)。有限和只需代数数、实对数和二对数。移位 Gauss 权重为正且和为 1，因此一致多项式逼近给出逐系数收敛。一个没有剩余积分符号的表示为
\[
 Q_{n_0}+\sum_{j\ge0}(Q_{2^{j+1}n_0}-Q_{2^j n_0}).
\]
此论证给固定开角的收敛，不给频率一致的截断误差或端点分布。浮点实现仅对舍入到 1 的内部节点取其前一个可表示数。

## 4 极点检查、半角实算和复现

在 \(u\to0\) 时 \(\xi_i\to\xi\)。自旋方位平均后的三体树乘 \(P(\xi)=1-2\xi(1-\xi)\)。两条混合测量按能量相加成为一条初级与母胶子测量。以 \(\int P(\xi)\,d\xi=2/3\)、\(\int P X\,d\xi=-13/9\)、\(\int P Y\,d\xi=71/54-2\zeta_2/3\) 代入，得到乘三体 Born 角测量的独立极点预测
\[
\begin{array}{c|ccc}
 &\nu^{-3}&\nu^{-2}&\nu^{-1}\\\hline
\delta^{-1}&0&4/3&4(a+b'-s)/3-26/9\\
\delta^0&-4/3&13/9&2(a^2+ab'+b'^2-s(a+b'))/3-13(a+b')/18+71/54-2\zeta_2/3 .
\end{array}
\]
[检查记录](../results/v20nasoft_check.json)用独立三体投影检验 PP、PS。半角最大缩放差 \(4.7\times10^{-12}\)。另外在 \(z=0.13,0.88\) 用 24 阶较低阶截断检验，最大缩放差 \(1.65\times10^{-7}\)。从 v4b 原始迹恢复的 PP 球面、PS 和 SS 圆周共九个点与解析角投影最大缩放差低于 \(10^{-14}\)。用 K 静系共线帽核对六个事件的胶子积分，最大缩放差低于 \(3.3\times10^{-15}\)。缩放差均为 \(|\Delta|/(1+|\mathrm{ref}|)\)。

[半角结果](../results/v20nasoft.json)中 \(n=50,\ d=4\) 的和为

| 幂次 | \(\nu^{-3}\) | \(\nu^{-2}\) | \(\nu^{-1}\) | \(\nu^0\) |
|---|---:|---:|---:|---:|
| \(\delta^{-1}\) | 0 | 4.8514405922 | −29.7517074436 | 101.45394545 |
| \(\delta^0\) | −4.8514405922 | 5.2557273083 | 55.4208434246 | −311.94074740 |

各探测对的 \(\nu^0\) 分量为

| 幂次 | PP | PS | SS |
|---|---:|---:|---:|
| \(\delta^{-1}\) | 0.2676755003 | 101.54627331 | −0.3600033639 |
| \(\delta^0\) | −0.2908614050 | −312.40283885 | 0.7529528486 |

由 44 阶增加至 50 阶，合计的两行有限项分别变化 \(1.26\times10^{-8}\) 和 \(4.75\times10^{-8}\) 以内。这些变化量用于判断收敛趋势，尚无认证误差半径。半角值仅属于这个软反项。

在项目根目录把 build/lib 和 src 加入 PYTHONPATH 后，运行 python src/v20nasoft.py --archive 生成半角数据，再运行 python tests/v20nasoft_check.py 生成检查记录。单点调用 python src/v20nasoft.py 0.5 -n 50 --degree 4。Python 的 evaluate(z,n,degree) 返回 PP、PS、SS、sum，每项都是上述两行四列。
