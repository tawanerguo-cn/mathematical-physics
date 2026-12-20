# \(C_F C_A T_F n_f\) 一圈三重共线切割

[52 个原始族的完整小计](../results/v20rvjet_exact_FAf.json) 沿用[前一个颜色的归一化](v20rvjet_exact.md)，取 \(b=-\epsilon\) 和 \(K=16A_{3,\mathrm{RV}}\)。去掉颜色后，我得到
\[
\begin{aligned}
K={}&\frac{67}{15\epsilon^3}+\frac{11624}{225\epsilon^2}
+\frac{1}{\epsilon}\left(\frac{1611937}{4050}-\frac{2099\pi^2}{540}
-\frac{64\zeta_3}{3}\right)\\
&+\frac{12705137551}{4860000}-\frac{925909\pi^2}{8100}
+\frac{12779\zeta_3}{15}-\frac{844\pi^4}{135}\\
&+\epsilon\left(\frac{1853793916351}{145800000}
-\frac{117986149\pi^2}{162000}+\frac{1404874\zeta_3}{675}
+\frac{7167361\pi^4}{64800}
-\frac{3248\pi^2\zeta_3}{9}-\frac{8672\zeta_5}{3}\right)+O(\epsilon^2).
\end{aligned}
\]
这是裸 RV 中 \(z^{-1+3b}\) 的系数换算所得，正向接触还要合并其他切割和反项。常数完全由有理运算、Gamma 展开与迭代积分计算。输入和分组遵循[接口约定](v20rvjet_guide.md)，每个原始三元键只出现一次。

|程序及分组|族数|处理方法|
|---|---:|---|
|[aan](../src/v20rvjet_aan.py) 的 splitlower、known、cross、eiks|10、18、12、4|单尺度角积分、双质量三角与有理参数位移|
|[atri](../src/v20rvjet_atri.py) 的 tri|2|在能量坐标中引入一对 Gauss 基|
|[astage](../src/v20rvjet_astage.py) 的 iso、one|2、2|四点函数的三层 Euler 积分|
|[jpent](../src/v20jpent_join.py) 的 pent7、pent14|1、1|对原始五边形降阶，包括 [普通盒](../src/v20rvjet_apent.py) 与 [i=1 三角](../src/v20rvjet_iweight.py) 两种收缩|

splitlower、known、iso 与独立的有限 b 算法比较，各阶 A 最大绝对差依次为 \(9.32\,10^{-20},9.47\,10^{-20},7.87\,10^{-19}\)。验证只覆盖表中相应分组。其余分组靠下述局部检查和最终的消极检验。五边形是单独的两个原始族，其收缩与图中原有的普通盒、三角可共用积分核，系数各自从原图取得。

## 普通盒的三种端点

用 [接口约定](v20rvjet_guide.md) 的 \(p=P=1-t,\ f=tz,\ q=t(1-z)\)。令 \(\ell=\alpha_0+\alpha_1,\ \xi=\alpha_0/\ell,\ \eta=\alpha_2/(1-\ell)\)，则
\[
{\cal F}_{0137}=\ell(1-\ell)[A\xi+B(1-\xi)],\qquad
A=1-t\eta,\quad B=tz(1-\eta).
\]
\(\ell\) 给 Beta 函数。把 \(\xi\) 的多项式在 \(A\xi+B(1-\xi)\) 上展开，积分后出现 \(A^{b+m},B^{b+m}\) 和 \((A-B)^{-n}\)。定义 \(L=zP/(1-z)\)，则
\[
 A-B=(1-z)(A+L)=(1-z)(B+L)/z.
\]
分别以 A 和 B 作变量。只需 \(X=1,P,tz\) 三个端点上
\[
 J_{mn}(X)=\int_0^X da\,a^{b+m}(a+L)^{-n},
 \qquad g_X=bJ_{01}(X).
\]

[端点约化](../src/v20rvjet_abox.py) 使用 \(a=(a+L)-L\) 与 \(\partial_a[a^{b+1}(a+L)^{1-n}]\)。在 \(A=B\) 处两端点差的原积分正则，所以以 \(A+L,B+L\) 表示后的对数原函数系数相反。四个基可以取为
\[
 1,\quad P^b,\quad(tz)^b,\quad g_1-g_P-g_{tz}.
\]
由 \(dg_X=b g_X\,d\log L+b X^b\,d\log[(X+L)/L]\) 立即得到常数留数矩阵。在先 \(t\to0\) 再 \(z\to0\) 的切向基点，四个分量取 \((1,1,1,0)\)。若改用 q 作为参考内边，则原 \(P=t(1-z),f=tz\)。此时三个 \(g_X\) 在 \(L\ll X\) 一侧都有 \(X^b-\Gamma(1+b)\Gamma(1-b)L^b\) 两个分支，最后一个基的初值变成 \(\Gamma(1+b)\Gamma(1-b)-1\)。这一扩展仅用于前三个颜色。

## 角平均与三层 Euler 系统

固定 u 和 z，记
\[
 m=u+z-2uz,\quad d^2=4u(1-u)z(1-z),\quad
 w=m+d\cos\phi,\quad \Delta=d^2-(w-m)^2.
\]
对 \(\cos\phi\) 取归一化权 \((1-\cos^2\phi)^{b-1/2}\)。三个测量给
\((a,c)/b=(3,3),(3,0),(0,3)\)，取
\[
 X=\langle w^a(1-w)^c\rangle,\quad
 Y=(u-z)\langle w^{a-1}(1-w)^c\rangle,\quad
 Z=(1-u-z)\langle w^a(1-w)^{c-1}\rangle .
\]
用 \(dw=dm+(w-m)d\log d\) 和 w 分部积分，可得到[六个字母的留数矩阵](../src/v20rvjet_acond.py)。对五边形收缩还需要 \({\rm Gram}=-(Pt/\rho)^2\Delta\)，用尖括号省略公共因子 \(w^a(1-w)^c\) 时
\[
\begin{aligned}
 (2b-1)d^2\langle 1/\Delta\rangle
 &=(2b+a+c)X-\frac{amY}{u-z}-\frac{c(1-m)Z}{1-u-z},\\
 (2b-1)\langle(w-m)/\Delta\rangle
 &=\frac{aY}{u-z}-\frac{cZ}{1-u-z}.
\end{aligned}
\]
前式来自对 \((w-m)\Delta^{b-1/2}w^a(1-w)^c\) 求导，后式省去 \(w-m\)。其余非负整次幂用 \(\Delta=-w^2+2mw-(u-z)^2\) 递推。若 \(a=0\) 且还乘以 \(1/w\)，用
\(m(1-m)-d^2=m(1-u-z)^2+(1-m)(u-z)^2\) 分离两个碰撞点。

按 \(u,z,t\) 依次积分，每层提出 b，根依次为
\[
 (0,1,z,1-z,1/t),\qquad (0,1,1/t,1-1/t),\qquad (0,1,2).
\]
留数为 \(bR_i\) 时，简单极点矩 \(W_i=b\int F\,du/(u-r_i)\) 在剩余变量中满足
\[
 dW_i=bR_{\rm ext}W_i+
 b\sum_{j\ne i}R_j(W_i-W_j)d\log(r_i-r_j).
\]
此处 \(R_{\rm ext}\) 已含外部对数微分。第一层只保留两端的普通矩及碰撞根处的 Y 或 Z，利用总导数消去 \(1/t\) 的矩。两个碰撞留数的交叉乘积为零，故这一层不需要 \(1-2z\)。见 [apush](../src/v20rvjet_apush.py) 和 [bsys](../src/v20rvjet_bsys.py)。后者保留零角指数所需的分量。孤立的共振行在起始约化与后续连接中均无反馈，先验证其列在其他行全零，且被积分的真实权在该行恒零，再删掉。

初值包括碰撞区域 \(u=zs\) 或 \(1-u=zs\)。角平均化为无质量横向泡图
\[
 \int_0^\infty s^{p-1}\langle(1+s+2\sqrt{s}\cos\phi)^a\rangle ds
 =\frac{\Gamma(h)\Gamma(p)\Gamma(h+a)\Gamma(-a-p)}
 {\Gamma(h-p)\Gamma(-a)\Gamma(h+p+a)},\qquad h=1+b.
\]
把该式与固定 u 的主区相加得到切向初值，代码对每阶再检查 \(1/t\) 的矩在初始点为零。最后一层用 \(x=1-t\) 化为字母 \(0,1,-1\) 的正则迭代积分。截断前逐项确认每层分部积分的有理逆在零点正则，末层逐项检查所需权不超过六。

## 其余两个角系统

交叉三角 \(N=(0,1,3,11)\) 的线性分母为 \(\Lambda=(1-r)\alpha_0+y\alpha_1\)。将 \(\alpha_1/(\alpha_0+\alpha_1)\) 留作最后参数，给出 \(H_n(w)={}_2F_1(1,1+n;1+n+b;w)\)，其中 \(w=x/(1-r)\)。由展开式直接得到
\[
 H_{n+1}(w)=\frac{1+n+b}{(1+n)w}(H_n(w)-1).
\]
用 \(t=y/(1-r),u=r/(1-y)\)，则 \(w=1-t\)。\((tH_0(1-t),1)\) 的两个留数除以 b 后第一行分别为 \((1,0),(-1,1)\)，第二行全零，可与横向 Gauss 系统取张量积。交换探测腿时同时交换两个留数。

五边形的 \(i=1\) 收缩带 \(\Lambda=\alpha_0+r\alpha_2\)，保留 [FFf 的六分量系统](v20rvjet_exact.md)，外部 \(1/(1-x)\) 带来额外根。在 [iweight](../src/v20rvjet_iweight.py) 中交换 w,z 的条件角色，再求出 [初值](../src/v20rvjet_ibnd.py)。末层附加根 \(1/2\) 用 \(s=2t-1\) 分成两段，取上下绕行的平均并保留端点切向尺度。除数值检查参数积分和角矩外，[irecheck](../src/v20rvjet_irecheck.py) 对同样含硬补因子与负内边幂的 FFf 泡图采用两种不同积分顺序，所有系数逐项相减为零。

## 复算

以下命令在项目目录运行。五边形汇总需先有 v20jpent 的 i0、i2、i3 结果。已生成的矩表和有理权在后续运行中会复用。

~~~powershell
$env:PYTHONPATH="$PWD\build\lib;$PWD\src"
$env:OPENBLAS_NUM_THREADS='1'
python src/v20rvjet_aan.py splitlower known cross eiks
python src/v20rvjet_atri.py
python src/v20rvjet_astage.py iso
python src/v20rvjet_astage.py one
python src/v20rvjet_afinal.py iso one
python src/v20rvjet_apent.py 7 14
python src/v20rvjet_iweight.py
python src/v20rvjet_ifinal.py
python src/v20jpent_join.py
python src/v20rvjet_ajoin.py
python tests/v20rvjet_cut1_test.py
python src/v20rvjet_irecheck.py
python tests/v20rvjet_FAf_test.py
~~~

