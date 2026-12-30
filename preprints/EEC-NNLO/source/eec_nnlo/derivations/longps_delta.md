# 纵横响应差的接触项

采用 [longps.md](longps.md) 的归一化，令
\[
 \Delta_{\rm open}=L_{PS}-\tfrac32 B_{f,PS}(\mu=Q)-\tfrac53 A_{Pg}.
\]
后两项合在一起是横向响应的 \([1/u]_+\) 积分，质量接触系数在纵横响应差中消去。谱函数的纵横差在全 EEC 区间的延拓为
\[
 \boxed{\Delta_{PS}=\Delta_{\rm open}+\frac{39}{64}\delta(z)+\frac32\delta(1-z).}
\]
这仅给出 [abvp.md](abvp.md) 所定义 \(\mathcal D\) 中的 PS 部分。它没有包括 SS 或基准横向结果的 EEC 接触项。纵向响应的两端必须和横向基准沿同一处方匹配。

## 1. 开区间积分与守恒

[longps_delta.json](../results/longps_delta.json) 给出逐项符号差、极限和积分。对 [longps.md](longps.md) 及 [mixed.md](mixed.md) 所得 HPL 用同一符号轨道化简，减去 \(5A_{Pg}/3\) 后，所有 \(1/z,1/(1-z)\) 塔消去。剩余的两端为
\[
\begin{aligned}
 \Delta_{\rm open}(z\to0)&=(2\pi^2-1468/75)\ln z+9\pi^2-36\zeta_3-413371/9000+o(1),\\
 \Delta_{\rm open}(z\to1)&=(2\pi^2-57/4)\ln(1-z)+247\pi^2/30-36\zeta_3-99/4+o(1).
\end{aligned}
\]
所以开区间函数是可积的。按 [longps.md](longps.md) 第 3 节的 Mellin 积分，同步移位并检查负幂消去后得到
\[
 \int_0^1 (1,z,z^2)\,\Delta_{\rm open}\,dz
 =\left(-\frac{135}{64},-\frac32,
 \frac{5289}{280}-\frac{5\pi^2}8-\frac{813\zeta_3}{70}\right),
\]
\[
 6\int_0^1 z(1-z)\Delta_{PS}\,dz
 =-\frac{17127}{140}+\frac{15\pi^2}4+\frac{2439\zeta_3}{35}
 =-1.558503872879177691086048009709\ldots .
\]

在固定初级运动学、固定 \(k\) 和非零 \(u=k^2\) 时，对每个初级腿 \(i\) 和全部次级腿 \(j\) 求和，未加权测量为 \(x_i\sum_j x_j/2\)，乘 \(z\) 后为 \(\sum_j s_{ij}/2=p_i\cdot k\)。这两项只依赖总动量。纵、横响应的整球平均均为 \(F\)，所以全分布的这两个矩都须为零。对一般光滑测试函数先减去在 0、1 间的线性插值，余项正比于 \(z(1-z)\)，可直接用开区间结果积分。下文的端区分析也表明只需点值，没有导数接触项。由此全分布必须补回开篇两项。以下从未投影核的两个极限分别验算该结论，不用这两个开区间积分作输入。

## 2. 前端独立投影

令 \(G_L-G=3(F-G)\)，在虚度上用 \(du\,u^{\nu-1}\) 正则化。采用 [moments_v0.md](moments_v0.md) 第 3 节的小角投影，记 \(t=x_1, A=1-t,W=t+Ar,h=r/W\)。在 \(\lambda=U\ell/(W_z+U\ell)\) 的前端缩放下
\[
 d=\sqrt{(1-\ell)^2+4h\ell},\qquad
 U F_\phi\to\frac{A+2t/A}{d}-Ah\ell\frac{1+\ell}{d^3}.
\]
\(d^{-3}\) 项显含 \(h\)，故与 \(\ell\simeq1,h\to0\) 重叠的角落可按同页估计。设各向同性核的首项为 \(z^{\nu-1}P_F(\nu)\)。由于角主积分 \(K_\nu=\int_0^\infty\ell^{\nu-1}d\ell/d\) 满足
\(\int_0^\infty \ell^\nu (1+\ell)d\ell/d^3=\nu K_\nu-(1-h)K'_\nu\)，
\[
 P_F=\int_0^1dt\int_0^1dr\ 2tAr(A^2t)^\nu h^\nu
 \left[(A+2t/A-Ah\nu)K_\nu+Ah(1-h)K'_\nu\right].
\]
撇号表示对 \(h\) 求导。用 \(h^\nu K_\nu=1/\nu+\nu g(h)+O(\nu^2)\)，其中
\[
 g(h)=\zeta_2-\operatorname{Li}_2(1-h)-\tfrac12\ln^2 h,\quad
 g'(h)=-\ln h/[h(1-h)].
\]
则方括号乘 \(h^\nu\) 等于
\[
 (A+2t/A)(1/\nu+\nu g(h))-A-\nu A\ln h+O(\nu^2).
\]
设 \(m(t)=\int_0^1 r\ln h\,dr\)，\(N(t)=\int_0^1 r g(h)\,dr\)。由 \(t\partial_t h=-h(1-h)\) 有 \(tN'=m\)，用 \(r^2/2\) 分部积分得 \(N(1)=1/2\)。另有
\[
 m(t)=-\frac{t(t\ln t+1-t)}{2(1-t)^2},\qquad
 m_n=\int_0^1 t^n m(t)dt=\frac{1-(n+2)(\zeta_2-H^{(2)}_{n+1})}{2}.
\]
因此 \(\int_0^1 2t(1+t^2)N(t)dt=3/4-m_1-m_3/2\)。余下 \(\ln^j(A^2t)\) 积分由 \(\partial_\nu^j B(n+1+\nu,1+2\nu)|_0\) 给出。得到
\[
\begin{aligned}
 P_F&=\frac{3}{4\nu}-\frac{47}{16}+\nu\left(\frac{871}{144}+\frac{5\pi^2}{24}\right)+O(\nu^2),\\
 P_G&=\frac{3}{4\nu}-\frac{47}{16}+\nu\left(\frac{3367}{576}+\frac{5\pi^2}{24}\right)+O(\nu^2),
\end{aligned}
\]
第二式从横向投影 [moments_v0.json](../results/moments_v0.json) 读入。\(z^{\nu-1}=\delta(z)/\nu+[1/z]_++O(\nu)\)，故 \(3(P_F-P_G)\) 在开区间没有首幂，并留下 \(+39/64\) 的前端接触系数。

## 3. 背端的光锥变量和方位积分

此节重新定义 \(x,r\)。取 \(q^+=q^-=1\)，\(p^\pm=p^0\pm p^3\)，令初级 \(p_1^- =1-A,p_1^+=0\)。用 \(x=k^+\)，\(r=p_3^+/k^+\)，\(u=x A\omega\)，\(x,A,r,\omega\in(0,1)\)。守恒与无质量条件给
\[
 B=x(1-A)+u,\quad |\boldsymbol k_T|^2=x A(1-x)(1-\omega),\quad
 \boldsymbol p_{3T}=r\boldsymbol k_T+\boldsymbol b,\quad
 |\boldsymbol b|^2=r(1-r)u.
\]
\(d\Omega_k/(4\pi)=dr\,d\phi/(2\pi)\)，\(\phi\) 为 \(\boldsymbol b\) 与 \(\boldsymbol k_T\) 夹角。以 \(a=1-x, b=2-x\)，有
\[
 R=\left|\sqrt{a(1-\omega)}+
 \sqrt{\omega(1-r)/r}\,e^{i\phi}\right|^2,\quad
 x_3=r(x+AR),\quad z=\frac{x}{x+AR},\quad \tau=1-z=\frac{AR}{x+AR}.
\]
在固定 \(u\) 时 \(dB=(1-A)dx\)，故含四个 PS 配对的 \(z\) 权测量在 \(dA\,dx\,dr\,d\omega/\omega\) 下给 \(2xr(1-A)^2\)。这里的一个 \(x\) 来自测量。若直接沿用固定角积分的 Jacobian 多乘一个 \(x\)，会错得 \(9/16\)。

### 为何只取 \(A=0\)

记 \(D_L=3(F-G)\)。用 \(z\tau^\eta\) 测试，\(\eta>0\)，在 \(A,x,\omega\) 固定时有 \(\int_0^1 dr\,r\langle D_L\rangle_\phi=0\)，因为交换 3、4 后 \(r\to1-r\)，且整球平均为零。可从 \(\tau^\eta\) 中扣掉用 \(R=a\) 计算的值。于是开区间的 \(z\) 矩可以写为
\[
 \lim_{\eta\downarrow0}
 \int_0^1\eta A^{\eta-1}dA\int_0^1 dx\,dr\,\frac{d\omega}\omega\,
 2xr(1-A)^2\left\langle
 A D_L\frac{(R/(x+AR))^\eta-(a/(x+Aa))^\eta}{\eta}
 \right\rangle_\phi .
\]
这里对 \(\eta>0\) 两端都由权抑制。质量积分的 \(\omega\to0\) 未分辨部分已在括号内局部消去。由生产密度矩阵的正性，\(|D_L|\le3F\)，代入 \(B=x(1-A+A\omega)\) 可知 \(x A(1-A)^2F\) 一致有界。差商的绝对值至多为
\(x^{-\eta}(R^\eta+a^\eta)|\ln(R/a)|\)。用 \(R\le4/r\)，选 \(0<\beta<1/2\)，可估计
\[
 \langle |\ln(R/a)|\rangle_\phi\le
 C_\beta [\omega/(ar)]^\beta(1+|\ln(1-\omega)|).
\]
当 \(\omega/(ar)<1/16\)，展开根式得到平方根级上界。余下区域从复数和中提出较大模，剩余 \(\ln|1+v e^{i\phi}|\) 在 \(0\le v\le1\) 的平均绝对值一致有界，可由 Fourier 系数平方可和验证。所以上界对 \(x,r,\omega\) 一致可积，例如取 \(0<\eta\le1/4,\beta=1/4\)。用 \(\eta A^{\eta-1}dA\) 的弱极限取 \(A=0\)，差商成为 \(\ln(R/a)\)。若换成在两端同时消失的光滑权 \(z(1-z)f(z)\)，同样扣掉 \(R=a\) 的值。权差被 \(C\min(1,A|R-a|/x)\) 控制，\(|R-a|\le C\sqrt{\omega}/r\)，所以可直接积分，没有导数接触项。

### 计算负的开区间 \(z\) 矩

令 \(h=2r-1,\ k_r=r(1-r),\ w=a(1-\omega)/\omega,\ D=b^2\omega-x^2-2a(1-\omega)\)。由 [bubbles.md](bubbles.md) 的原始迹，\(X/B\to h\)，\(Y/A=h-bh\omega+4\sqrt{a k_r\omega(1-\omega)}\cos\phi\)，得到
\[
 \lim_{A\to0} A D_L=
 \frac9{4x}\left[D(h^2-1/3)-8b h\omega\sqrt{k_r w}\cos\phi
 +8w\omega k_r\cos(2\phi)\right].
\]
\(\ln R\) 的均值为 \(\ln\max(a(1-\omega),\omega(1-r)/r)\)，一阶和二阶余弦矩为 \(v,-v^2/2\)，其中 \(v^2\) 为较小项与较大项之比。这来自 \(\ln(1+v e^{i\phi})\) 级数。设 \(d=1/(1+w)\)，两项在 \(r=d\) 相交。与 \(r\) 无关的常数从零次谐波消去后，三个 \(r\) 积分为
\[
\begin{aligned}
 I_0&=\int_0^d r(h^2-1/3)\ln\frac{1-r}{wr}\,dr=d^2(1-2d)/6,\\
 I_1&=\int_0^d wr^2h\,dr+\int_d^1r(1-r)h\,dr=d^2(1-d)/6,\\
 I_2&=\int_0^d w^2r^3\,dr+\int_d^1r(1-r)^2\,dr=(1-d)^2(2d+1)/12 .
\end{aligned}
\]
代回 \(\omega=ad/(1-xd)\)。全谱的 \(z\) 矩为零，背端接触项是所算开区间 \(z\) 矩的相反数，故
\[
\begin{aligned}
 d_1&=-\frac92\int_0^1dx\int_0^1\frac{d\omega}{\omega}
 [D I_0-8b\omega I_1-4\omega I_2]\\
 &=\int_0^1 dx\int_0^1 dd\left[\frac{3d}2+\frac34
 \left(1+\frac x{xd-1}+\frac{1-x}{(xd-1)^2}\right)\right]\\
 &=\int_0^1dx\left[\frac94+\frac34\ln(1-x)\right]=\frac32 .
\end{aligned}
\]
此处与全角路线独立的部分是四体相空间变量、极限、质量减除和角积分，两者共用原始迹和守恒。

## 4. 复算

在项目根目录，使用已生成的横向和纵向 HPL 以及前端横向投影，运行

~~~sh
python src/longps_delta.py
OPENBLAS_NUM_THREADS=1 python tests/test_longps_delta.py -v
~~~

[longps_delta_checks.json](../results/longps_delta_checks.json) 在九点将差值表达式与直接组合的两条曲线核对，最大绝对差小于 \(3.52\times10^{-47}\)。以 \(v^p/2,1-v^p/2\) 两支做 \(n\) 点 Gauss–Legendre 积分。\((n,p)=(22,4),(44,6),(53,8)\) 时，前 6 个 \(z^k\) 开区间矩的最大绝对差分别小于 \(6.27\times10^{-10},4.88\times10^{-17},1.52\times10^{-22}\)。中档网格未达到最初预设的 \(2\times10^{-18}\) 阈值，保留初次日志 data/longps_delta_tests_n44.log 后增加第三档并提高保护位。网格差仅作为数值收敛诊断。
