# FFA 四维角反项及三共线常数

本页只含 \(\gamma^*\to q_a\bar q_b\gamma ij\) 的固定逆序对，用 [混合辐射的记号和软积分](v20mix.md)。实际色系数需另加同味交换。在所有三体测量中记
\(L_k={\cal L}[(\rho_g H^k)^\nu]\)，其中 \(g\) 是硬系唯一的辐射。令
\[
 q_{mn}=\nu\int_0^1 x^{m\nu}(1-x)^{n\nu}p_q(x)dx,\quad
 p_q(x)=\frac{1+x^2}{1-x},\quad X=x(1-x),
\]
\[
 P_g=\nu\int_0^1 X^{2\nu}(X^{-1}-2+X)dx,\quad d_q=q_{02}-g_2,\quad d_g=P_g-g_2,\quad
 \mu(m,n)=q_{mn}-2g_n/n.
\]
最后一个差在 \(n=0\) 取光滑延拓，特别地 \(\mu(0,0)=-3\nu/2\)。以下给出的角项 \(\widehat{\cal A}\) 已乘 \(\nu^4\)。同 [纯阿贝尔推导](v20pure.md)，在真实树、各软投影和它们的每个角主部一起附上 \(\Phi_\nu\)。软面上保留系尺度之比为 \(1+O(E_{\rm soft})\)，各角面逐项用同一算子提取主部。于是原维数调节量和 \(\nu\) 都可在减净的差中取零，最终使用四维量求 \([\nu^4]\{\nu^4(R-S-D+O)-\widehat{\cal A}\}\)。外上界和内单面的定义严格沿用 [v20 角项](v20ang.md)，外上界换成别的函数时有限项一般会变。

## 单角投影

记 \(\widehat K=\nu^2 K\)。在 \(q\to q(x)+\gamma(y)\) 的角面上 \(y=1-x\)，\(\rho_\gamma=y^2\tau_{q\gamma}\) 而 \(T_{ij}\) 不变。在 \(g\to i(x)+j(y)\) 面上 \(T_{ij}=X^2 u\rho_g\)，其中 \(u=s_{ij}/X\)。外部带色软插入定义为
\[
 W_a=\nu\int_0^1y^{2\nu}p_q(x)\widehat K(xH,xA,B)dx-g_2\widehat K(H,A,B).
\]
\(W_b\) 交换 \(A,B\)。逐项单角之和为
\[
\begin{split}
 \widehat{\cal C}
  ={}&2\nu^2 d_q G_A[T_{ij}^\nu]
   +2\nu^2d_g G_F[(\rho_1\rho_2)^\nu]
   -4d_g g_1^2 L_1-{\cal L}[W_a+W_b]\\
   &-\frac{16}3 g_{1/2}g_{3/2}[\mu(0,5/2)-\mu(1/2,2)]L_{3/2}.
\end{split}
\]

第一行前两项已扣对内的软投影。第三项中，\(S_\gamma,D_{\rm corr}\) 各产生 \(-2P_g g_1^2L_1\)，\(O-D\) 的独立项和 \(O_{\rm corr}\) 各给 \(2g_2g_1^2L_1\)。有序项的末发射与首发射合并时，使用软发射角界 \(u=s_{ij}/(E_j/E_i)<1\)。最后一行来自 \(S_g,O_{\rm corr}\) 的人工 \(a\parallel i\) 和 \(b\parallel i\) 单面。取 \(q=xP,i=yP\)，\(r=s_{bj}/H,\ t=s_{Pj}/H\)，则
\(T_{ij}=y^2 H^{3/2}\sqrt{\tau_{qi}}r^{1/2}t^{3/2}\)。
剩下的两个外偶极指数分别为 \(\exp[-c_*(t+r/y)]\) 和 \(\exp[-c_*(t+r/x)]\)。角积分给 \(2/\nu\)，辐射的两维 Gamma 矩给 \(4g_{1/2}g_{3/2}(y^{\nu/2}-x^{\nu/2})/(3\nu^2)\)。有序项改用 \(x=1,y\in(0,\infty)\) 且能量测度为 \(2e^{-c_* y}dy/y\)，合并即得上述差。

\(W_a\) 也能解析求完。记 \(\lambda_1=2a+(b-h)/2,\lambda_3=(3a+b)/2\)，其中 \(a,b,h\) 是三条边的对数。沿用软积分中的 \(A_1,A_2\)，令
\[
 F(R)=\int_0^1p_q(x)[\operatorname{Li}_3(-R/x)-\operatorname{Li}_3(-R)]dx.
\]
三线母积分中只有第一和第三条边会变。它们的第二列留数起始幂在 \(x\) 缩放下不变，因此
\[
 W_a=d_q\widehat K+A_1(q_{3/2,2}-q_{02})
 (e^{\lambda_1\nu}-e^{\lambda_3\nu})
 +\nu^4\left[\frac12F(B/H)-F(B/A)\right]+O(\nu^5).
\]

取 \(u=-1/R,t=\ln R,L_j=\operatorname{Li}_j(u)\)，三重对数反演及几何级数积分给
\[
\begin{split}
 F(R)={}&\frac{(3t^2+\pi^2)X_1-3t X_2+X_3}6
 -2(\operatorname{Li}_{3,1}(u)+L_4)+\tfrac32 L_3-I_1-I_2,\\
 X_k={}&(-1)^k k![2\zeta_{k+1}-1-2^{-k-1}],\\
 I_m={}&L_3/m-L_2/m^2+L_1/m^3-
 (L_1-\sum_{j=1}^m u^j/j)/(m^3 u^m).
\end{split}
\]
其中 \(\operatorname{Li}_{3,1}(-s)\) 在 \(s>1\) 时可用
\[
 \operatorname{Li}_{3,1}(-1/s)+\frac{\ln^4s}{24}
 -\ln s\,\operatorname{Li}_3(-1/s)-2\operatorname{Li}_4(-1/s)-\frac74\zeta_4+\zeta_3\ln s.
\]
对 \(\ln s\) 求两次导数并在 \(s=1\) 核对函数值及一阶导数即可证明。

## 三共线

只有单端 \(qij\) 三共线，另有不交对 \(q\gamma,ij\)。真实三共线 \(\widehat{\cal T}\) 见 [积分代码](../src/v20mixtri.py) 和 [结果](../results/v20mixtri.json)。内层先并 \(ij\) 后，外层用 \(xy\tau_{qg}<1\) 和 \(\rho_g=y^2\tau_{qg}\) 给 \(q_{-1,1}P_g\)。连通双软的外界 \(M=t\tau_{qi}+r\tau_{qj}<1\) 留下与 \(\bar L\) 同一角积分，只把一个 \(g_2\) 换为 1。其内层 \(ij\) 先并时，外角界给 \(2g_1 P_g\)。

剩余是 \(S_g-O_{\rm corr}\) 同一面上的联合角积分及其内层单面。外夸克分裂 \(q(x),i(y)\) 时 \(x=1-y\)，有序项取 \(x=1,y\in(0,\infty)\)。用
\[
 {\cal D}[f]=\nu\int_0^1dy\,p_q(1-y)f(1-y,y)
 -2\nu\int_0^\infty e^{-c_*y} f(1,y)\frac{dy}y,\qquad
 {\cal D}[x^{m\nu}y^{n\nu}]=\mu(m,n).
\]
在横平面将 \(q\) 放在原点、\(i,j\) 放在向量 \(v,w\)，记 \(\xi=|v|^2,\eta=|w|^2,\sigma=|v-w|^2\)，\(j\) 的能量为 \(r\)。调节量为
\(T_{ij}=y^2 r^2\sigma\sqrt{\xi\eta}\)。软核依次为
\[
 \frac{e^{-c_*r/y}}{\sigma},\qquad
 -\frac{e^{-c_*r/x}}{\eta},\qquad
 \frac{\xi e^{-c_*r(\eta/y+\sigma/x)/\xi}}{\eta\sigma}
\]
配 \(d\xi/\xi\,dr/r\,d^2w/\pi\)。三个上界取 \(xy\xi+r\sigma,xy\xi+r\eta,xy\xi<1\)。
令 \(U(s)=\nu^2 I_\nu(1/2,1,1/2;s,1)\) 和 \(V(s)=\nu^2 I_\nu(1/2,1/2,1;s,1)\)。前两项把角上界换为同尺度指数，齐次积分除以 \(g_2\)。最后一项先积分 \(r,\xi\)，再对 \(w/\sqrt\xi\) 反演，所得角积分仍是同一 \(I_\nu\)。于是联合项为
\[
 \begin{split}
 {\cal J}={\cal D}\left[
 \frac{\nu}{g_2}\int_0^\infty t^{\nu/2}e^{-c_*t}\frac{dt}{t}
 \left\{y^{2\nu}x^{-\nu/2}U(t/x)-y^{3\nu/2}V(t/y)\right\}
 +\frac12(y/x)^{\nu/2}U(y/x)\right].
 \end{split}
\]
两个外项的超几何函数扣 1 后均在 \(t=0\) 消失，故从 \(\nu^4\) 起。对 \({\cal D}\) 还需再乘 \(\nu\)。特别是第二项必须先合并能量差
\([p_q(1-y)\theta(1-y)-2e^{-c_*y}/y]dy\)，其零端可积；分开对 \(t/y\) 展开会出现伪极点。内部项还留一个三重对数。最后得到
\[
 \begin{split}
 {\cal J}={}&{2g_{1/2}A_1\over g_2}\,[\mu(-1/2,2)-\mu(0,3/2)]
 +A_2[\mu(-2,2)-2\mu(0,0)]+\frac{A_1}2\mu(-1/2,1/2)\\
 &+\frac{\nu^4}4[-6\zeta_4+3\zeta_3-\zeta_2/2-2J]+O(\nu^5).
 \end{split}
\]
三重对数的实发射部分由代换 \(w=(1-x)/x\) 化为
\[
 \int_0^\infty\left[\frac1{1+w}+\frac1{(1+w)^3}\right]\operatorname{Li}_3(-w)\frac{dw}w
 =2C_3-\frac32 C_2+\frac12 C_1,\quad
 C_j=\int_0^\infty \operatorname{Li}_j(-w)\frac{dw}{w(1+w)}.
\]
再换 \(t=w/(1+w)\)，用 \(\operatorname{Li}_2(t/(t-1)),\operatorname{Li}_3(t/(t-1))\) 的反演式，得 \(C_1=-\zeta_2,C_2=-2\zeta_3,C_3=-3\zeta_4\)。

联合项内部的 \(qj\) 单面按 \(x^2\eta<1\) 投影后，第二、三项精确抵消。\(ij\) 按 \(y^2\sigma<1\) 有两份贡献。\(qi\) 按 \(\xi<1\) 只有两个外项。内层之和为
\[
 {\cal P}=g_2\mu(-1,1)+\frac83g_{1/2}[\mu(0,5/2)-\mu(1/2,2)] .
\]
所以
\[
 K_q=\widehat{\cal T}-q_{-1,1}P_g-({\cal J}-{\cal P})
             -(\nu^4D_{\rm corr}/g_2-2g_1P_g),
 \qquad \widehat{\cal A}=\widehat{\cal C}+(2K_q-2d_qd_g)L_0 .
\]
\(K_q\) 右边后三个括号或乘积的前两项分别为 \((2,-31/6),(0,3/4),(-3/2,11/4)\)。它们要求 \(\widehat{\cal T}\) 以 \((1/2,-5/3)\) 开始，和独立实发射计算相合。在 \(O-D-\widehat{\cal A}/\nu^4\) 中，常数 \(J\) 的系数为 \(L_2(0)-L_0(0)=0\)。[完整实现](../src/v20mixcounter.py) 直接利用这一抵消。所有 \(\nu^4\) 以下的三体矩及分数矩用围绕零点的 Cauchy 求积，三体上的非单项式 \(K,F\) 用端点幂代换的一维 Legendre 求积。
