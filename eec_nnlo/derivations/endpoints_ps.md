# PS 的解析角积分、数值复核与最高味数接触项

这里 PS 指一个 primary 和一个 secondary 探测器，含四个等价标号。振幅的归一化、衰变张量和维数极点抵消见 [bubbles.md](bubbles.md)。本节从同一四维核出发，独立于后两重 GPL 约化做变量变换和数值积分。因而可以检验 GPL 变换及边界。两条路线共用上游的振幅核和本节第一步解析积分。

## 在 \(\lambda\) 上做 IBP

暂令 \(A=1-t,\ L=1-zt,\ U=ztA/L,\ V=t-U,\ y=Ar/L,\ W=V+y,\ K=t+y=U+W\)。
\(t,r,\lambda\in(0,1)\)，\(u=Ar\lambda\)，定义
\[
 m=U+(W-U)\lambda,\quad H=K^2-4Ur,\quad
 D^2=\Delta=m^2-4U(W-r)\lambda(1-\lambda)=p+q\lambda+H\lambda^2,
 \quad p=U^2,\quad q=2U(2r-K).
\]
因为 \(W-r=V(1-r)>0\)，\(4pH-q^2=16U^2r(W-r)>0\)，故取 \(D>0\)，且 \(D(0)=U,D(1)=W\)。置
\[
 P=2rU+u,\quad Q=r(2-\lambda),\quad Y_0=A(Q-1),\quad
 d=r\lambda[A+U-(2-\lambda)(W-U)] .
\]
原数值核中的 \(d+Qm=P\) 直接化简了自旋关联项
\(\langle(X/B-Y_0/A)^2\rangle=mP^2/D^3-2QP/D+Q^2\)。
于是方位平均 \(G_\phi\) 满足
\[
 \tfrac43 G_\phi=R+T/D+N/D^3 ,
\]
\[
 \begin{aligned}
 R&=(2m-2P-2(2+u))/A-u/A^2-Q^2/u,\\
 T&=A+\big[2(2+u)(1-A+u)+P^2+Y_0^2\big]/A+2QP/u,\\
 N&=-m(u+P^2/u).
 \end{aligned}
\]
\(R,T,N\) 是 \(\lambda^{-1}\) 至 \(\lambda^2\) 的 Laurent 多项式。分项积分先取 \(\operatorname{Re}\nu>2\) 以确保下限边界项消失，最后按解析延拓取近零 Laurent 级数。令
\[
 K_s=\int_0^1\frac{\lambda^{s-1}}D d\lambda,\qquad
 E_s=\int_0^1\frac{\lambda^{s-1}}{D^3}d\lambda,\qquad
 \alpha=\frac{4H}{4pH-q^2},\quad\beta=\frac{2q}{4pH-q^2}.
\]
利用
\(\partial_\lambda[(\alpha\lambda+\beta)/D]=D^{-3}\)
以及 \(\partial_\lambda(\lambda^sD)\) 给出两条带边界的恒等式
\[
 E_s=\frac{\alpha+\beta}{W}-(s-1)(\alpha K_s+\beta K_{s-1}),\qquad
 (s+1)H K_{s+2}+(s+1/2)q K_{s+1}+spK_s=W .
\]
故将 \(R_i,T_i,N_i\) 分别乘 \(1/(\nu+i),K_{\nu+i},E_{\nu+i}\)，对 \(i=-1,\ldots,2\) 求和，降到 \(K_\nu,K_{\nu+1}\) 及 \(1\)。所需结果是
\[
 \frac43\int_0^1d\lambda\,\lambda^{\nu-1}G_\phi
  =(C_0+C_1\nu+C_2\nu^2)K_\nu+(B_0+B_1\nu)K_{\nu+1}
    +D_{-1}/\nu+D_0+D_1\nu+O(\nu^2).
\]
八个有理系数由 src/endpoints_ps.py 的 rational 明列。tests/test_endpoints_ps.py 的 test_exact 从上式的 \(R,T,N\) 和 IBP 独立生成每个系数作符号比对，另核对留数恰为
\(\frac32[r^2+(1-r)^2](A/U+U/A+2V/(AU))\)（含 \(3/4\)）。

## 两个主积分的实分支

以 \(\sigma=\sqrt H,\ a=(K+\sigma)/2,\ b=(K-\sigma)/2\) 表示两根，此处 \(a\) 仅表示根。\(ab=Ur\)，由 \((U-a)(U-b)=-U(W-r)<0\) 有 \(b<U<a\)。取
\[
 X=\sigma/a,\quad Y=(U-b)/U=1-r/a,\quad c=U/a,\qquad
 \lambda=\frac{cx(1-Yx)}{1-Xx}.
\]
则 \(0<Y<X<1\)，端点固定，\(D=U+\sigma\lambda-2(U-b)x\)，\(d\lambda/D=dx/(a-\sigma x)>0\)。
设 \(\ell=\ln c,\ L_x=\ln(1-X),\ L_y=\ln(1-Y)\)，定义
\[
 F(X,Y)=\int_0^1\frac{X\,dx}{1-Xx}\ln(1-Yx)
 =-L_x\ln(1-Y/X)
   +\operatorname{Li}_2\!\left(\frac{-Y(1-X)}{X-Y}\right)
   -\operatorname{Li}_2\!\left(\frac{-Y}{X-Y}\right).
\]
代换 \(1-Xx\) 即得右式，分部积分给 \(F(X,Y)+F(Y,X)=-L_x L_y\)。
\(K_\nu\) 的测度变为 \(\lambda^\nu[1/x+Y/(1-Yx)]dx/U\)。在 \(1/x\) 项单独减去 \((cx)^\nu\) 并解析回加 \(c^\nu/\nu\)，其余可按 \(\nu\) 逐项展开。由此
\[
\begin{aligned}
 U K_\nu={}&\frac1\nu+\ell-L_y
   +\nu\big[\tfrac12\ell^2+\operatorname{Li}_2(X)-2\operatorname{Li}_2(Y)
   -\ell L_y-\tfrac12L_y^2+L_x L_y+F(X,Y)\big]+O(\nu^2),\\
 \sigma K_{\nu+1}={}&-L_x
   +\nu\big[-\ell L_x-\operatorname{Li}_2(X)+F(X,Y)+\tfrac12L_x^2\big]+O(\nu^2).
\end{aligned}
\]
src/endpoints_ps.py 里的 integrated 返回 \(\int\lambda^{\nu-1}G_\phi=g/\nu+h+k\nu+\cdots\) 中的三元组。直接比较采取 85 位 mpmath 对原核积分，有限项和线性项用 \((G_\phi(\lambda)-G_\phi(0))\ln^j(\lambda)/\lambda\)，在 \(U/(U+W)\) 处分段，截去 \(\lambda<10^{-52}\)。四个固定内部点与 55 位闭式的差除以 \(\max(1,|\mathrm{ref}|)\) 均小于 \(2\times10^{-49}\)。此误差仅指这些点和该数值截断，数据在 results/endpoints_ps_checks.json。

## 独立的二维积分

记 \(J=t^2 A^2/(2L^3)\)，\(l_0=\ln(Ar)-5/3\)，则 PS 的三个去色密度依次为
\[
 4Jr\left(g,\ \frac23[h+l_0g],\
 \frac49[2k+2l_0h+(l_0^2-\pi^2/3)g]\right)dt\,dr .
\]
余下两重积分可沿 [mixed.md](mixed.md) 的 GPL 路线处理。此处另外做数值积分。取
\(G=A/L,\ w=Gr/a\)。有 \(t=(1-G)/(1-zG)\) 及
\(r=tw(1-zw)/(G(1-w))\)。后者对 \(w\) 的导数为
\(t[1-2zw+zw^2]/[G(1-w)^2]>0\)。\(r=0,1\) 对应 \(w=0,G\)。再令 \(G=w+(1-w)x\)，这里 \(x,w\) 是新的单位正方形坐标。置
\[
 D_1=1-z+z(1-w)(1-x),\quad T_1=1-zw,\quad
 P_1=1-z+z(1-w)^2,\quad D_2=1-z+z(1-w)^2(1-x).
\]
则
\[
\begin{aligned}
 t&=(1-x)(1-w)/D_1,\quad A=(1-z)G/D_1,\quad U=ztG,\quad
 a=(1-x)T_1/D_1,\quad b=ztw,\quad r=aw/G,\\
 X&=P_1/T_1,\quad Y=x(1-w)/G,\qquad X-Y=wD_2/(GT_1),\\
 |dt\,dr|&=(1-z)(1-x)P_1\,dx\,dw/(D_1^3G).
\end{aligned}
\]
把正方形分成 \(w>x\) 和 \(w<x\) 两个三角形，以 \((w,x)=(s,sv)\) 及 \((sv,s)\) 消去 \(G=0\) 的共同零点，Jacobian 为 \(s\)。每一维用 Gauss–Legendre 的 \(n\) 点经 \(u^p/2,1-u^p/2\) 两支映射，分别保留变量和补量。C++ 求值器将负参数 \(\operatorname{Li}_2(-x)\) 写为
\(-\operatorname{Li}_2(x/(1+x))-\ln^2(1+x)/2\)，再用反射关系把正参数压到 \([0,1/2]\)，此时 \(N\) 项幂级数的绝对余项不超过 \(2^{-N}/(N+1)^2\)。binary128 用 116 项，long double 用 68 项。该界限只约束单次级数截断，不包含累积舍入和相空间求积。

首轮核对在 \(z=1/2\) 得到 67.05748，和三重直接积分不符。最小复现点 \(z=0.5,w=0.3,x=0.7\) 揭示 \(F\) 的 \(X-Y\) 中少乘一个 \(1-w\) 因子。这里必须用 \(D_2\)，已修正为上式并在所有点重算。修正后 \(C_{ff}^{PS}(1/2)=66.4860091526588664\)。另外，端点程序输入 48 位的 \(z,1-z\) 两列时，早期缓冲区过短，已扩至 256 字符，旧失败日志在 data/endpoints_contact_longrow_failure.log。

## 用开区间数据反演接触项

取每个阶数 \(n=1,2,3\) 中 \(C_F(T_F n_f)^{n-1}\) 的系数。用 PP、SS 的封闭多对数式和以上 PS 二维积分，得到整个开区间的 \(f_n(z)\)。按 [endpoints.md](endpoints.md) 约定从其减掉两端的普通函数塔，得到 \(R_n(z)\)。定义
\[
 B_n^*=\sum_k(-1)^k k! (c_{n,k}-d_{n,k}),\quad
 V_{0,n}=\tfrac12 r_n+B_n^*-\int_0^1(1-z)R_n(z)dz,\quad
 V_{1,n}=\tfrac12 r_n-B_n^*-\int_0^1 zR_n(z)dz .
\]
两式分别来自全分布的 \(1-z\) 和 \(z\) 权矩。两个接触项均只使用总截面、加号系数及开区间函数求得，彼此不作输入。\(V_1\) 可以对照独立的背端因子化值，\(V_0\) 可对照单独的前向匹配计算。被用于求解的守恒关系不再计为额外检验。另在同一批节点直接积 \(6z(1-z)f_n\) 来对照独立的 C-parameter 矩约化。

| \(n_z,p_z\) | PS 每维 \(n,p\) | \(V_{0,3}\) | \(V_{1,3}-V_{1,3}^{\rm EMV}\) | C 参数矩差 |
|---|---|---:|---:|---:|
|18,4|54,6|−12.07644421739763|−1.42e−7|1.48e−6|
|30,5|78,7|−12.07644420815052|3.32e−11|−3.93e−10|
|44,6|96,8|−12.07644420815220|−2.40e−14|7.40e−14|
|64,7|126,8|−12.07644420815220|−2.54e−15|−4.72e−18|

最细两层的 \(V_{0,3}\) 相差 \(4.83\times10^{-15}\)。据此记录数值 \(V_{0,3}^{ff}\simeq-12.0764442081522\)，不将网格差视作严格误差界。results/endpoints_contact.json 还记录了前两阶的两端接触项差和 \(\int R_n,\int zR_n\)。输出额外位数供排查重算差异。三阶 V0_delta 字段为空表示该脚本未采用解析正向接触项作输入。

## 复现

在项目根目录运行

~~~sh
python tests/test_endpoints_ps.py -v
g++ -std=c++17 -O3 -DPS_LONG src/endpoints_ps_quad.cpp -o build/endpoints_ps
build/endpoints_ps 80 6 < data/endpoints_ps_z.txt
python src/endpoints_contact.py --table
python src/endpoints_contact.py
~~~

最后两个命令在临时目录自动编译。--table 用 libquadmath 对比 \((n,p)=(76,7),(104,7)\) 两组 binary128 与 \((128,6)\) 的 long double 结果，写 results/endpoints_ps.csv。接触项脚本用 64 位十进制工作精度处理节点、权重、PP、SS 和加号减除，PS 采用 long double 并在输入端同时传高精度 \(z,1-z\)。尽管极小的补量可能使 long double 的 \(z\) 舍入为 1，分母中的 \(1-z\) 始终取独立传入的正数。

### 后验交叉对照

以上积分完成后，另行取得最高味数前向接触项的解析投影（results/moments_v0.json），
\[
 V_{0,3}^{ff}=-\frac{742}{45}\zeta_3+\frac{2257}{16200}\pi^2+\frac{7738451}{1215000}.
\]
最后一层数值减去此值为 \(-1.13\times10^{-14}\)。这个偏差略大于最后两层之差，再次表明网格差仅作收敛诊断。两条提取路线共享配分归一化及能动量守恒，分别采用实测角度的二维积分和虚度 Mellin 投影。区别在积分次序、局部减除与解析求值方式，不能取代独立振幅计算。

运行 python tests/test_endpoints_contact.py -v 可从现有结果生成 results/endpoints_crosscheck.json，并即时编译 C++ 在三点重做较低阶数值积分。对照 results/nf2.csv 中 GPL/HPL 求值，标准九点 \(C_{ff}^{PS}\) 绝对差最大 \(1.84\times10^{-20}\) 以内，相对差最大 \(1.06\times10^{-23}\) 以内。上述最大偏差只涵盖 \(0.01\le z\le0.99\) 的指定九点。更靠近两端须按表中差值增加工作精度和节点。
