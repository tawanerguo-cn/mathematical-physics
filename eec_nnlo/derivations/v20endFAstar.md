# 五变量换元与 \(I_*\) 的 \(b^1\) 系数

[主积分](v20edgemaster.md) 的式 (1) 经过 Pfaff 变换后，可直接保留 \(b\) 的完整幂。下文取原来的能量规范 \(x=1\)，把原 Schwinger 参数 \(t\) 改记为 \(\tau\)。沿用该文的 \(D,H,F_0,F_1,m\)，记
\[
 \mathcal W=\frac{yD}{s\Sigma^4H^2},\qquad
 \mathcal Q=\frac{y^4rsH^3}{\Sigma^8 D^3 F_0 F_1},\qquad
 R=\frac{ysm^2}{D F_0 F_1},\qquad
 {\cal P}(b)=\frac{8e^{-3\gamma_E b}\Gamma(2-2b)}{(1+b)\Gamma(1+b)} .
\]
令 \(d\mu=dy\,dr\,ds\,da\,d\tau\)。到所需阶有
\[
 \frac{I_*}{\mathcal P(b)}
 =\int_{\mathbb R_+^5}d\mu\,\mathcal W\mathcal Q^b
 \left(\frac1b+R\right)
 + b\,{\cal H}+O(b^2),\qquad
 {\cal H}=\int_{\mathbb R_+^5}d\mu\,\mathcal W h_1(R).
\]
包含 \(h_1(R)\) 的单项可在 \(b=0\) 积分，其端点幂次见上文。[独立计算的 \({\cal H}\)](../results/v20edgeH.json) 在这里仅加一次。第一项已经包含减除法中来自 \(f_1,f_2\) 和 \(R\) 乘对数的部分。

## 正半轴上的双有理映射

取五条独立正射线 \((\xi,g,\ell,t,v)\)，置
\[
 X=1+\xi,\quad Z=1+g,\quad L=1+\ell,\quad T=1+t,\quad V=1+v,\quad
 d=1+\xi Z,\quad N=g+dL.
\]
换元为
\[
 s=\xi Z,\qquad a=\frac{dL}{g},\qquad
 r=\frac{d(g\ell+tZL)}N,\qquad
 y=\frac{dZLT}{Nv},\qquad
 \tau=\frac{\ell TV}{tv}.
\]
该换元无需分扇。令 \(C=1+a/(1+s)\)，\(\rho=(1+a)r/(1+s)\)，\(\lambda=(1+a)y/(1+s)\)。逆变换为
\[
 v=\frac{C+\rho}{\lambda},\quad
 \ell=\frac{\rho\tau}{\tau+C+\rho+\lambda},\quad
 t=\frac{\rho-\ell}{C+\ell},\quad
 g=\frac{(1+s)L}{a},\quad \xi=\frac sZ .
\]
正性由 \(0<\ell<\rho\) 立即得到。雅可比绝对值为
\[
 J_5=\frac{d^3Z^2L^2T^2V(g\ell+tZL)}{g^2N^2v^3t^2}.
\]
定义 \(j=T+v,\ k=tL+\ell,\ \Delta=TV+\xi v\)，则三个所需因子变成
\[
 \boxed{\begin{aligned}
 J_5\mathcal W&=\frac{gNTvj}{\xi t Z^4 L^3 V d^3\Delta^4},\\
 R&=\frac{\xi gtTL}{Xjk},\\
 \mathcal Q&=\frac{\xi N^4 t^2 v^6 T^5 V}{X Z^2 L^3g d^2 k j^3\Delta^8}.
 \end{aligned}}
\]
[符号测试](../tests/v20endFAstar.py) 在五变量有理函数域内核对两个复合、三个因子和带方向的雅可比。按上述输入顺序和输出顺序 \((y,r,s,a,\tau)\)，雅可比符号为负。程序另用三个有理点与高精度数值微分核对。

## 射线积分与结果

[程序](../src/v20endFAstar.py) 分别按 \((\ell,g,\xi,t,v)\)、\((g,\ell,\xi,t,v)\) 两个次序积分。例如先积 \(\ell\) 时，含该变量的非平凡多项式只有 \(L,N,k\)。积完 \(g\) 后除坐标外只余
\[
 1+\xi,\quad 1+t,\quad 1+v,\quad
 1+\xi+t,\quad 1+t+v,\quad (1+t)(1+v)+\xi v .
\]
积完 \(\xi\) 后涉及 \(t\) 的多项式为 \(1+t,1+t+v,1+t(1+v)\)，末轴极点为 \(0,-1,-2\)。两个次序都以有理递推保留到 \(b^7\)，最后除去五次射线积分和显式 \(1/b\) 的 \(b^6\)。[结果表](../results/v20endFAstar.json) 的 raw 为含两项的和，pieces 给出单独计算的 \(R\) 项与由差得到的 \(1/b\) 项。顶层 b 已计入 \(\mathcal H\) 及公共因子。

令 \(\lambda_2=\log 2,\ L_4=\operatorname{Li}_4(1/2)\)。直接积分在 \(b^1\) 的结果为
\[
\begin{aligned}
 [b^1]\int d\mu\,\mathcal W\mathcal Q^b(1/b+R)
 ={}&\frac{6886195}{62208}+\frac{17539\pi^2}{3456}
 -\frac{6385\zeta_3}{288}-\frac{9047\pi^4}{12960}\\
 &-\frac{199\pi^2\zeta_3}{36}+21\zeta_5
 +\frac{32L_4}3+\frac49(\lambda_2^4-\pi^2\lambda_2^2).
\end{aligned}
\]
加上 \(\mathcal H\) 后，含 \(L_4,\lambda_2\) 的项都消去。乘回 \(\mathcal P(b)\) 恰好复现此前的 \(b^{-3}\) 至 \(b^0\)，并得到
\[
 \boxed{[b^1]I_*=
 \frac{1188257}{972}+\frac{5969\pi^2}{108}
 -\frac{5165\zeta_3}{18}-\frac{38897\pi^4}{6480}
 -\frac{781\pi^2\zeta_3}{18}+184\zeta_5}
 \simeq514.367868532399689 .
\]
