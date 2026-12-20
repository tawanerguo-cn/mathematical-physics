# 次级 Abelian 辐射的初次级探测对

对 [abvp.md](abvp.md) 的两圈真空极化切口，剥去 \(a^3 C_F^2 T_F n_f\)，采用 \(a=\alpha_s/(2\pi)\)、\(\sigma_0\) 归一化和 \(Q^2=1\)。PS 指一个初级探测器及一个次级探测器，已对标号求和。次级系统静系中，带能量的单探测器响应是 \((3/2)G_L\)，见 [abmom.md](abmom.md) 第 1 节的 Dalitz 投影。割泡系数 \(2/3\) 乘 \(3/2\) 得 1。记 \(G\) 为树级二体的横向响应，\(d=p_3-p_4\)、\(k=p_3+p_4\)、\(u=k^2\)。在只测次级单点时，可用二体运动学编码任意方向和其反向，赋予纵向响应
\[
 G_L=3H_{dd}/u=3F-2G,\qquad \langle G_L\rangle_{\Omega_k}=F.
\]
\(H^{\alpha\beta}\) 为 [bubbles.md](bubbles.md) 第 2 节的初级产生张量。两点均测次级时须用完整次级二点响应，此处没有包含该项。开区间 PS 的答案为
\[
 C^{\rm ab}_{PS}(z;L_\mu)=L_{PS}(z)
 +(4\zeta_3-55/12-L_\mu)A_{Pg}(z),\qquad L_\mu=\ln(\mu^2/Q^2).
\]
本页的函数与代码分别返回 \(A_{Pg},L_{PS}\)，保留质量接触系数在外。横纵差和 EEC 两端的接触项另见 [longps_delta.md](longps_delta.md)。

## 1. 全角实函数

记 \(l=\ln z,\ Y=\ln(1-z),\ Z=\zeta_2,\ U_2=\operatorname{Li}_2(z),\ V_3=\operatorname{Li}_3(z)+\operatorname{Li}_3(1-z)\)。取实分支。设
\[
\begin{aligned}
 R&=96z(z-1)(5z^2-5z+1),\quad S=\frac{4z^2-14z+13}{z^5},\\
 P&=480z^3-720z^2+256z-8,\\
 N_l&=14400z^8-32400z^7+22480z^6-4500z^5-4z^4-8z^3+131z^2-489z+330,\\
 N_Y&=14400z^9-39600z^8+36880z^7-12540z^6+836z^5+32z^4+151z^3-485z^2+464z-98,\\
 N_0&=21600z^7-43200z^6+23820z^5-2220z^4-124z^3-85z^2-1263z+1032.
\end{aligned}
\]
则
\[
\begin{aligned}
 A_{Pg}&=S Y+\frac{53z^2-123z+78}{6z^4(1-z)},\\
 L_{PS}&= R\left[l(Z+U_2-Y^2)+Y(2Z-U_2)-3V_3\right]\\
 &\quad+\left(P+\frac{-4z^2+54z-55}{5z^5}\right)lY+\frac S2Y^2
 -8(2z-1)(30z^2-30z+1)Z\\
 &\quad+\left(2P+\frac{12z^2+38z-45}{5z^5}\right)U_2
 +\frac{-6zN_l l+6N_Y Y+zN_0}{180 z^5(1-z)}.
\end{aligned}
\]
在中点 \(A_{Pg}=3.401698221238917357206671460035\ldots\)，\(L_{PS}=-17.450047028441352644191033988327\ldots\)。[longps_classical.json](../results/longps_classical.json) 按基底指数记录各个系数，分子用降幂整数表，分母是 \(D z^a(1-z)^b\)。极限中表观的高次极点消去，记 \(v=1-z\)，
\[
\begin{aligned}
 zA_{Pg}&=3/4+9z/10+O(z^2),\\
 zL_{PS}&=3l/4-47/16+z(11l/10-30847/1800+4\pi^2/3)+O(z^2|l|),\\
 v A_{Pg}&=4/3+v(3Y+49/6)+O(v^2|Y|),\\
 v L_{PS}&=4Y/3-22/9+v(3Y^2/2+15Y/2-169/12+3\pi^2/2)+O(v^2 Y^2).
\end{aligned}
\]
代码从实函数展开到未乘距离的三次项，\(\operatorname{Li}_3(1-z)\) 在小角用 \(-\operatorname{Li}_2(1-z)/(1-z)\) 逐项积分和常数 \(\zeta_3\)。高次分母导致数值相消，求值器在两端增加保护位。传十进制字符串可保留靠近 1 的补量。

## 2. 测量减除和解析积分

沿用 [endpoints_ps.md](endpoints_ps.md) 的坐标
\[
\begin{gathered}
 t=x_1,\quad A=1-t,\quad L=1-zt,\quad y=x_3=Ar/L,\quad U=ztA/L,
 \quad V=t-U,\quad K=t+y,\quad W=K-U,\\
 J=t^2A^2/(2L^3),\quad u=Ar\lambda,\quad H=K^2-4Ur,\quad
 m=U+(W-U)\lambda,\quad D^2=U^2+2U(2r-K)\lambda+H\lambda^2 .
\end{gathered}
\]
实方根取正，\(t,r,\lambda\in(0,1)\)。在余对 24 静系，\(\lambda\) 是 34 的半角正弦平方。对 \(B=1-x_2\) 的方位平均为 \(\langle B\rangle=m,\langle 1/B\rangle=1/D,\langle 1/B^2\rangle=m/D^3\)。故
\[
 F_\phi=m/A+A/D-u/A^2-u m/D^3+
 2(1+u)\big[(1-A+u)/D-1\big]/A .
\]
记 \(g(\lambda)=3F_\phi-2G_\phi\)，横向 \(G_\phi\) 见 [endpoints_ps.md](endpoints_ps.md)。零质量极限为
\[
 g_0=6r(1-r)\left(\frac U A+\frac A U+\frac{2V}{AU}\right).
\]
因为 \(4\int_0^1 r\,6r(1-r)dr=2\)，留数正好是无质量两个初级与胶子的配对。固定 \(z\) 时，令
\[
 B_{PS}(u)=\int_0^1dt\int_0^1dr\ 4Jr\,\theta(Ar-u) g\big(u/(Ar)\big),\qquad A_{Pg}=B_{PS}(0).
\]
这里的质量测量函数 \(B_{PS}(u)\) 与 NLO 系数 \(B_{f,PS}(z)\) 用自变量区分。把上限外的测量权延拓为零，得
\[
 L_{PS}=\int_0^1\frac{B_{PS}(u)-A_{Pg}}u\,du
 =\int_0^1dt\int_0^1dr\ 4Jr\left[g_0\ln(Ar)+\int_0^1\frac{g(\lambda)-g_0}\lambda\,d\lambda\right].
\]
质量加号的上限为 1，故必须保留 \(\ln(Ar)\) 项。对固定内部角度，此处可以先做 Mellin 积分 \(u^{\nu-1}\) 再提取有限项，沿用 [mixed.md](mixed.md) 的正方形变换。这个顺序在取整个 EEC 的矩时需另行检验。

### 两个角主积分

令 \(K_s=\int_0^1 d\lambda\,\lambda^{s-1}/D\)。对 \(F_\phi\) 的 \(D^{-3}\) 项，用
\[
 \partial_\lambda[(K\lambda-U)/D]=2Ur\,m/D^3,
\quad
 -\int_0^1 d\lambda\,\lambda^{\nu-1}u m/D^3=
 -\frac A{2U}[1-\nu(KK_{\nu+1}-UK_\nu)].
\]
\(\lambda=1\) 的边界为 \((K-U)/D(1)=1\)，下端取正实部 \(\nu\)。再用
\[
 (\nu+1)H K_{\nu+2}+(\nu+1/2)2U(2r-K)K_{\nu+1}+\nu U^2 K_\nu=W
\]
消去 \(K_{\nu+2}\)。将积分写成
\[
 (C_0+C_1\nu)K_\nu+B_0 K_{\nu+1}+D_{-1}/\nu+D_0+O(\nu).
\]
写 \(T=2Ar^2\)，对于 \(F_\phi\) 这五个系数为
\[
\begin{aligned}
 C_0&=A+2(1-A)/A,\qquad C_1=-TU^2/H-A/2,\\
 B_0&=2r(2-A)-TU(2r-K)/H,\quad D_{-1}=(U-2)/A,\\
 D_0&=(K-2U-2Ar-r)/A+T(K-U)/H-A/(2U).
\end{aligned}
\]
[longps_generate.py](../src/longps_generate.py) 将每个系数乘 4 再减去 [endpoints_ps.py](../src/endpoints_ps.py) 中 \((4/3)G_\phi\) 的对应系数的两倍，得到 \((4/3)g\) 的系数。以下 \(C_i,B_0,D_i\) 均指已组合者。设
\[
 s=(K+\sqrt H)/2,\quad w=t/s,\quad f=\frac{1-w}{1-zw},\quad
 \rho=zwf=Ur/s^2,\quad c=U/s .
\]
由两主积分的实分支，\(UK_\nu=1/\nu+2\ln c-\ln\rho+O(\nu),\sqrt H K_{\nu+1}=-\ln\rho+O(\nu)\)。变换到 \(s,w\) 单位正方形，设
\[
 \mathcal J=\frac{3s^4w^2 f(1-\rho)}{2(1-zw)L},\quad
 P_i=\mathcal JC_i/U,\quad Q_0=\mathcal J B_0/\sqrt H,\quad d_i=\mathcal JD_{i-1}.
\]
含 \(3/4\) 的测量 Jacobian 已计入 \(\mathcal J\)，有
\[
 (A_{Pg},L_{PS})=\int_0^1 ds\int_0^1dw\,(h_0,h_1),\quad
 h_0=P_0+d_0,\quad h_1=P_1+d_1+2P_0\ln c-(P_0+Q_0)\ln\rho+h_0\ln(Ar).
\]
共用的纯函数基底以 \(\ln(Ar)-5/3\) 为一个元素，故先补回 \(5h_0/3\)。先后对 \(s,w\) 作 [mixed.md](mixed.md) 第 2、3 节的 Hermite 约化，重极点的有理原函数给边界，纯函数微分降权。对两个被积函数，第一重剩 4、15 项，第二重的边界与简单极点分别为 (32,4)、(126,28) 项。参数微分后由 \(\xi=0\) 的边界固定积分常数，得到 [longps_gpl.json](../results/longps_gpl.json) 和 [longps_hpl.json](../results/longps_hpl.json)。留数与横向 PS 的 HPL 逐项完全相同，有限部分为 29 项，最高权为三。整个生成过程不拟合样本。

### 固定字母到实变量

约定 \(p=i\sqrt{(1-z)/z},\xi=1/p\)，\(G(a,\vec b;\xi)\) 的积分核是 \(d\xi/(\xi-a)\)。HPL 文件每一行 [word,l,m,n,[num,den]] 表示
\[
 \frac{\mathrm{num}(p)}{\mathrm{den}(p)}\ln^l z\,\zeta_2^m\zeta_3^n G(\mathrm{word};\xi).
\]
多项式由 \([k,a,b]\mapsto (a/b)p^k\) 逐项相加。所有幂次为偶数，各字中非零字母的全部符号组合具有相同的有理系数，程序逐组断言。令 \(X=\xi^2=-z/(1-z)\)，因非零字母核之和为 \(d\ln(1-\xi^2)\)，零字母核为 \(d\ln X/2\)，无尾零的字求和给 \(2^{-n_0}G(|\mathrm{word}|;X)\)，\(n_0\) 为零的个数。最后
\[
\begin{aligned}
 G(1;X)&=-Y,\quad G(0,1;X)=U_2+Y^2/2,\\
 G(0,0,1;X)&=V_3-\zeta_3-ZY+lY^2/2-Y^3/6,\\
 G(1,0,1;X)+2G(0,1,1;X)&=G(1;X)G(0,1;X).
\end{aligned}
\]
前三式可由微分及 \(z=0\) 的连续极限验证。末式由 shuffle 给出，整理后剩余的 \(G(0,1,1)\) 恰消去，得到第 1 节。

## 3. 矩与独立检验

记 \(M_t(f)=\int_0^1 z^{t-1}f(z)dz\)。在收敛域对 beta 函数微分及分部积分，得到
\[
\begin{aligned}
 M_t(1)&=1/t,\quad M_t(Y)=-H_t/t,\quad M_t(Y^2)=(H_t^2+H_t^{(2)})/t,\\
 tM_t(U_2)&=Z+M_t(Y),\qquad tM_t(\operatorname{Li}_3(z))=\zeta_3-M_t(U_2).
\end{aligned}
\]
\(H_t=\psi(1+t)+\gamma_E, H_t^{(2)}=Z-H_t'\)。乘 \(l\) 对应 \(\partial_t\)。对正整数 \(t\)，\(M_t(\operatorname{Li}_3(1-z))\) 以 \((1-z)^{t-1}\) 展开后用末式。以 \((z^t-1)/t\) 为原函数，再用 \(\int_0^1Y^2 dz/z=2\zeta_3\)，有
\[
 tM_t(Y U_2)=-\sum_{j=1}^t M_j(U_2)+M_t(Y^2)-2\zeta_3.
\]
所有需延拓的非正整数参数项同时移位 \(t\to t+\delta\)，以 \(H_\delta=\sum_{j\ge1}(-1)^{j+1}\zeta_{j+1}\delta^j\) 和移位递推展开。按相同 \(\delta\) 合并后，负幂精确为零。取有限项，得到
\[
\begin{aligned}
 6\int_0^1 z(1-z)A_{Pg}\,dz &=4\pi^2-205/6,\\
 6\int_0^1 z(1-z)L_{PS}\,dz &=34483/1260-2\pi^2/3-1464\zeta_3/35\\
 &=-29.492598984951046394864105162060\ldots .
\end{aligned}
\]
另乘 \(z^k\) 的 \(k=1,2,3\) 结果见 [longps_moment.json](../results/longps_moment.json)。权在两端消失，故均对 EEC 接触项无依赖。

[longps_check.json](../results/longps_check.json) 给出原始数值，以下误差均为在指定点和精度下观测的差值，不作为全区间严格误差界。

- 在 4 组 \(t,z,r,\lambda\) 上直接用 Dirac 矩阵缩并 \(d_\alpha V^{\mu\alpha}\)，384 点方位平均后与 \(3F_\phi-2G_\phi\) 比较，最大相对差 \(1.05\times10^{-14}\)。此检验独立于标量约化，仍共用单探测器纵向系数。
- 取 68 位精度，直接积 \((g(\lambda)-g_0)/\lambda\)，在 \(U/K\) 分段，截掉 \(\lambda<10^{-33}\)。三个内部点与角 IBP 的差除以 \(\max(1,|\mathrm{ref}|)\) 最大 \(2.61\times10^{-32}\)。
- C++ 以原始三重积分在九点检验，\(t,r\) 各用 \(x^3/2,1-x^3/2\) 两支，\(\lambda\) 在 \(U/K\) 分开，各取 Gauss–Legendre 的 \(n\) 点。\(n=26,48,84\) 时 \(L_{PS}\) 最大相对差依次为 \(2.85\times10^{-7},7.76\times10^{-9},2.84\times10^{-10}\) 以内，最细网格的 \(A_{Pg}\) 相对差小于 \(4.85\times10^{-18}\)。
- 同九点的 HPL 与实函数、不同保护位的重复实函数，最大相对差分别小于 \(6.04\times10^{-54},1.08\times10^{-41}\)。另验两端距离 \(10^{-23}\) 的首两幂。对 8 个解析矩用数值积分复核，\(z\) 采用两支 \(x^p/2,1-x^p/2\)，\((n,p)=(28,6),(50,8)\) 时最大绝对差分别小于 \(2.30\times10^{-14},8.44\times10^{-22}\)。

## 4. 复现

在项目根目录，先确保横向 PS 基底文件可用，再运行

~~~sh
PYTHONPATH=build/lib python src/longps_generate.py
python src/longps_classical.py
python src/longps.py
python src/longps_moment.py
OPENBLAS_NUM_THREADS=1 python tests/test_longps.py -v
~~~

日常求值仅需 mpmath 和 [longps_classical.json](../results/longps_classical.json)，调用 \(\mathtt{longps.components(z,digits=24)}\) 返回留数和有限项。生成器另需 python-flint，实函数化简及矩使用 SymPy，测试另需 NumPy、C++17。初次运行在写出时遇到 fmpz 序列化错误，改为精确整数后重跑通过。早期矩程序在大表达式上直接作级数展开过慢，当前版先按所需阶数截断各因子。初始化和重跑日志保存在 data/longps*.log。
