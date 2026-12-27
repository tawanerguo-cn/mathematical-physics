# 七个切口的共同软积分

这里计算的是一条给定第五斜率射线的贡献。图的覆盖见[图与射线的双向核对](04_routes.md)，该射线的留数与全软动量展开的关系见[留数匹配](05_matching.md)。本节要证，对同一个带标号的前向图，把两个未测量硬支路与一个软顶点在切口两侧的位置求和，每一阶齐次系数都为零。

## 1．同一张图上的八种侧别

取度规 \(+---\)，\(D=4+2b=2h+2\)，\(\theta=\pi b\)，\(\omega=e^{-i\theta}\)。探测动量的和为 \(P=p_1+p_2\)，\(A=P^2\)，\(N\) 是 \(P\) 的光状极限。两条未测量的硬腿在底面取值 \(h_5,h_6\)。先在 \(N,h_5,h_6\) 两两不平行、能量非零的开集上工作，记 \(s_{ij}=2h_i\cdot h_j\)，其中 \(h_N=N\)。

把紧挨探测支路的顶点 \(U_N\) 固定在振幅一侧 L。三条软边的路由为
\[
 U_N\xrightarrow{\ M\ }W,\qquad W\xrightarrow{\ q\ }U_5,\qquad
 W\xrightarrow{\ r\ }U_6,\qquad M=q+r.
\]
将 \(U_N\) 放在共轭侧 R 的情形由复共轭给出。沿硬支路，左硬核送往 \(U_i\) 的动量为 \(Q_i\)，送往右硬核的为 \(Q_i+k_i\)，其中 \(k_5=q,\ k_6=r\)。有 \(Q_5+Q_6=Q_{\rm tot}-P-M\)。

按动量流出的顶点在前、流入的顶点在后的约定，标量传播子为
\[
 D_{LL}=\frac{i}{k^2+i0},\quad D_{RR}=\frac{-i}{k^2-i0},\quad
 D_{LR}=2\pi\delta_+(k^2),\quad D_{RL}=2\pi\delta_-(k^2).
\]
用闭合时间路径上固定的 Wick 收缩，保留带方向的费米子线、鬼线和协变规范分子。切割费米线的负能量分子与反粒子符号按原来的有向动量合并，闭圈负号与颜色迹都保留。未测支路的重标号、鬼态和相同粒子的组合因子应在带标号收缩层面处理。这里用到的测量对只依赖 \(p_1,p_2\)。因而同一组的公共张量和硬测量权不随 \(W,U_5,U_6\) 的侧别改变。对具有额外味道、荷或极化筛选的观测量，这一步须重证。

记 \(u_i=Q_i^2,\ v_i=(Q_i+k_i)^2\)。在共同的硬变量内点，\(2h_5,-2h_6\) 独立，\(u_5,u_6\) 可同时作局部坐标。写 \(v_i=u_i+a_i+R_i,\ a_i=2h_i\cdot k_i\)，其中 \(R_i\) 是高阶反冲。取 \(c\) 为 \(W\) 所在侧。除共同常数，沿一条未测支路需要求和的两项为
\[
 \frac{\delta(v_i)}{u_i+i0} D_{cL}(k_i)
 +\frac{\delta(u_i)}{v_i-i0}D_{cR}(k_i).
\]
顶点换侧的负号与未切传播子从 \(i\) 变成 \(-i\) 的负号抵消。硬腿能量符号在内点固定。对任何有限阶，先作 \(R_i^s\partial_{a_i}^s/s!\) 展开，导数只作用在移位的括号上。公共因子连同 \(R_i^s\) 再按 \(u_5,u_6\) 展开。即使 \(R_i\) 同时依赖两条硬腿，对每个 Taylor 单项也只需下面一个恒等式
\[
\begin{aligned}
 &\int du\,u^j
 \left[\frac{\delta(u+a)D_{cL}}{u+i0}
             +\frac{\delta(u)D_{cR}}{u+a-i0}\right]\\
 &\qquad =
 \begin{cases}
 (D_{cR}-D_{cL})/(a-i0), & j=0,\\
 (-a)^{j-1}D_{cL},&j\ge1 .
 \end{cases}
\end{aligned}
\]
高阶导数使第一类分母的次数升高，第二类仍是多项式或零。缺一条旁观支路分母的情形在第 6 节处理。

## 2．三个正参数核

保留两条硬支路分母，分别记其次幂为 \(d,e\)，母支路含 \((A+2N\cdot M+i0)^{-l}\)。额外的 \(N\cdot M\) 分母与多项式分子放到后面处理。令 \(\epsilon_i=+1\) 表示 \(U_i=R\)，\(\epsilon_i=-1\) 表示 \(U_i=L\)。为了把左支路的负号翻成正不变量，用
\[
 (a-i0)^{-d}=e^{i\pi d}(-a+i0)^{-d}.
\]

用 \(t,u,v>0\) 分别表示母支路、5、6 的 Schwinger 参数。为生成张量引入两个向量源
\[
 x=tN+\epsilon_5 u h_5+\xi,\qquad y=tN+\epsilon_6 v h_6+\eta.
\]
记
\[
 X=\epsilon_5 x^2,\qquad Y=\epsilon_6 y^2,\qquad
 Z=-\epsilon_5\epsilon_6(x-y)^2 .
\]
零源时它们就是 \(tu\,s_{N5},tv\,s_{N6},uv\,s_{56}\)，全为正数。下文的 \(\exp(-2x\cdot q-2y\cdot r)\) 在虚圈中是高斯完成平方的生成记号。先按指定 \(i0\) 求 Fourier 边值，或在原衰变图的同号二森林表示中作参数旋转，再取齐次项。不能把它作为任意实闵氏回路动量上的衰减因子。左虚圈的旋转给 \(i e^{-i\pi D/2}=i\omega\)，右虚圈给 \(-i\omega^{-1}\)，这里尚未乘各条线自带的 \(i\) 或 \(-i\)。

每个软动量使用 \(d^Dq/(2\pi)^D\)。正能壳的变换为
\[
 \int\frac{d^Dq}{(2\pi)^D}\,2\pi\delta_+(q^2)e^{-2x\cdot q}
 =\frac{\Gamma(h)}{(4\pi)^{D/2}}(x^2)^{-h}.
\]
提出两次积分共同的 \((4\pi)^{-D}\) 及方向相位。以下三个核对应零条、一条和两条软线被切开。其他排列由 \(X,Y,Z\) 置换产生。

### 零条实软线

三条虚线取参数 \(a_0,a_5,a_6\)，令 \(\mathcal U=a_0a_5+a_0a_6+a_5a_6\)。全左的正核为
\[
 K_V=\int_0^\infty da_0\,da_5\,da_6\,\mathcal U^{-h-1}
 \exp[-(X a_6+Y a_5+Z a_0)/\mathcal U].
\]
这是对 \(q,r\) 的两元高斯。令 \((\rho_X,\rho_Y,\rho_Z)=(a_6,a_5,a_0)/\mathcal U\)，对数测度 Jacobian 的绝对值为 1。变换后为
\[
 \int_{\rho_i>0} d^3\rho\,
 (\rho_X\rho_Y+\rho_X\rho_Z+\rho_Y\rho_Z)^{b-1}
 e^{-\rho_X X-\rho_Y Y-\rho_Z Z}.
\]

### 一条实软线

以 \(q\) 被切开的 LRL 为例，合并 \(r,M\) 的参数为总尺度 \(w\) 与比例 \(\lambda\)。完成平方给 \(\exp(-Y/w)\)，余下壳上的源为 \(x-\lambda y\)，其平方是 \((1-\lambda)X+\lambda Z+\lambda(1-\lambda)Y\)。用 \(\int_0^\infty w^{-h}e^{-Y/w}dw=\Gamma(b)Y^{-b}\) 即得。为统一记号，将作为二次系数的变量放在首位
\[
 K_B(Z;X,Y)=\Gamma(h)\Gamma(b) Z^{-b}
 \int_0^1
 [\lambda X+(1-\lambda)Y+\lambda(1-\lambda)Z]^{-h}d\lambda .
\]
LRL 对应 \(K_B(Y;X,Z)\)，LLR 对应 \(K_B(X;Y,Z)\)。RRR 切的是 \(M\)。取 \(r=M-q\) 后合并右侧 \(q,r\) 两条虚线，得到 \(K_B(Z;X,Y)\)，相位与左虚圈相反。

### 两条实软线

LRR 中 \(q,r\) 为正能壳，未切分母是 \(2q\cdot r\)。给它引入参数 \(a_0\)，先积分 \(q\) 得到 \(\Gamma(h)(X+2a_0 x\cdot r)^{-h}\)。对该幂再引入参数 \(w\)，积分 \(r\)，用 \(\tau=a_0w\) 并积掉 \(w\)，得到
\[
 \Gamma(h)\Gamma(b) X^{-b}\int_0^\infty
 [Y+\tau(X+Y+Z)+\tau^2 X]^{-h}d\tau.
\]
以 \(\lambda=\tau/(1+\tau)\) 改写为
\[
 K_R(Z;X,Y)=\Gamma(h)\Gamma(b)X^{-b}
 \int_0^1\frac{(1-\lambda)^{2b}\,d\lambda}
 {[\lambda X+(1-\lambda)Y+\lambda(1-\lambda)Z]^h}.
\]
原双壳积分保证 \(X,Y\) 对称。RLR 中的正能动量为 \(M,-q\)，\(r=M+(-q)\)，线性换元的绝对 Jacobian 为 1。两源变为 \(y,y-x\)，对应 \(K_R(X;Y,Z)\)。RRL 同理给 \(K_R(Y;X,Z)\)。RLL 要求 \(M\) 未来向而 \(q,r\) 同时过去向。公共原点可先在大维数下对两条过去壳作卷积，得到 \(\theta(-M^0)\theta(M^2)(M^2)^{D/2-2}\) 乘常数，与未来壳的乘积为零，随后作维数延拓。

## 3．双 Mellin 积分只剩三种正弦

令
\[
 p=2h-1=1+2b,\qquad
 \alpha=p-e,\quad\beta=p-d,\quad\gamma=d+e-p .
\]
首先固定 \(t\)，用**不含** \(1/\Gamma(d)\Gamma(e)\) 的测度 \(u^{d-1}v^{e-1}du\,dv\) 积分。所有核共享
\[
 G=\frac{\Gamma(b)}{\pi}\prod_{j\in\{\alpha,\beta,\gamma\}}
 \Gamma(j)\Gamma(j-b),\qquad
 \mathcal M=G\,(t s_{N5})^{-\alpha}(t s_{N6})^{-\beta}s_{56}^{-\gamma}.
\]
这里和下文三因子乘积按位置计重数。以 \(\mathcal M\) 为单位，三个核分别为
\[
 V=\sin\theta,\qquad B_j=\sin\pi j,\qquad R_j=\sin\pi(j-b).
\]
\(B_\gamma,R_\gamma\) 的首变量是 \(Z\)，下标 \(\alpha,\beta\) 对应首变量 \(X,Y\)。

为核对这一步，任意正数 \(a,c,g\) 满足
\[
 \int_0^\infty\!\!\int_0^\infty
 \frac{u^{m-1}v^{n-1}du\,dv}{(au+cv+guv)^H}
 =\frac{\Gamma(H-m)\Gamma(H-n)\Gamma(m+n-H)}{\Gamma(H)}
  a^{n-H}c^{m-H}g^{H-m-n}.
\]
先取三个 Gamma 参数实部皆正，依次作两个 Beta 积分。以下三式仅列除共同不变量幂后的系数。

* 对 \(K_B(Z;X,Y)\)，三项的 Dirichlet 指数为 \(\alpha,\beta,\gamma-b\)。余下比例积分为 \(\mathrm B(\alpha-b,\beta-b)\)，所以结果是
\[
 \Gamma(b)\Gamma(\alpha)\Gamma(\beta)\Gamma(\gamma-b)
 \frac{\Gamma(\alpha-b)\Gamma(\beta-b)}{\Gamma(1-\gamma)}
 =G\,B_\gamma .
\]
* 对 \(K_R(Z;X,Y)\)，三个指数为 \(\alpha-b,\beta,\gamma\)，比例积分为 \(\mathrm B(\beta-b,\alpha)\)，故
\[
 \Gamma(b)\Gamma(\alpha-b)\Gamma(\beta)\Gamma(\gamma)
 \frac{\Gamma(\beta-b)\Gamma(\alpha)}{\Gamma(h-\gamma)}
 =G\,R_\gamma .
\]
* 对 \(K_V\)，在 \(\rho\) 表示中令 \(y_i=\rho_i X_i\)，\(X_i=X,Y,Z\)。被积式中出现
\[
 (XYZ)^{-b}\,[X y_Y y_Z+Y y_X y_Z+Z y_X y_Y]^{b-1}
 e^{-y_X-y_Y-y_Z}.
\]
因此 \(u,v\) 积分给三项 \(\alpha-b,\beta-b,\gamma-b\)，剩下三个 \(y_i\) 的 Gamma 积分给 \(\alpha,\beta,\gamma\)。系数是
\[
 \frac{\prod_{j=\alpha,\beta,\gamma}\Gamma(j)\Gamma(j-b)}{\Gamma(1-b)}
 =G\,V .
\]
三个等号的最后一步都只用反射公式。实数 \(0<b<1\)，\(\alpha,\beta,\gamma>b\) 是共同收敛域，例如三者都取 \(p/3\)。这个积分计算给出各自的亚纯函数。

若母支路的唯一分母为 \((A+2N\cdot M+i0)^l\) 的倒数，再乘回测度与相位后的共同因子是
\[
 \mathcal N=\frac{i G}{(4\pi)^D}
 \frac{\Gamma(l-\alpha-\beta)}
      {\Gamma(l)\Gamma(d)\Gamma(e)}
 A^{\alpha+\beta-l}s_{N5}^{-\alpha}s_{N6}^{-\beta}s_{56}^{-\gamma}.
\]
先取 \(\Re l>\Re(\alpha+\beta)\)。若还含 \((c\,2N\cdot M+i0)^{-j}\) 且 \(c>0\)，总参数变成 \(t_0+ct_1\)，母支路的积分因子相应为
\[
 c^{-j}\frac{\Gamma(P'-j)\Gamma(l+j-P')}{\Gamma(P')\Gamma(l)}
 A^{P'-l-j},\qquad P'=\alpha+\beta .
\]
这也可由部分分式得到。没有任何带 \(A\) 的近壳分母时，所有软动量共同伸缩的积分无尺度。张量项只使以上参数产生整数移位。

## 4．按原切口计相位

令 \(D_d=e^{i\pi d},D_e=e^{i\pi e}\)。每行都除以 \(\mathcal N\)。表中“支路与顶点”包括硬壳积分的相对号、翻转负不变量的相位和 \(W=R\) 的顶点负号。比如在 LRL 中，两个左虚传播子乘一次左圈旋转给 \(i^2(i\omega)=-i\omega\)，第五支路取正，第六支路取 \(-D_e\)。

| \(W,U_5,U_6\) | 正能实软线 | 传播子积分 | 支路与顶点 | 乘积 |
|---|---|---|---|---|
| LLL | 无 | \(\omega^2 V\) | \(D_dD_e\) | \(D_dD_e\omega^2 V\) |
| LRL | \(q\) | \(-\omega B_\beta\) | \(-D_e\) | \(D_e\omega B_\beta\) |
| LLR | \(r\) | \(-\omega B_\alpha\) | \(-D_d\) | \(D_d\omega B_\alpha\) |
| LRR | \(q,r\) | \(R_\gamma\) | \(1\) | \(R_\gamma\) |
| RRR | \(M\) | \(\omega^{-1}B_\gamma\) | \(-1\) | \(-\omega^{-1} B_\gamma\) |
| RLR | \(M,-q\) | \(-R_\alpha\) | \(D_d\) | \(-D_d R_\alpha\) |
| RRL | \(M,-r\) | \(-R_\beta\) | \(D_e\) | \(-D_e R_\beta\) |

最后一列的和等于
\[
 D_dD_e\omega^2 V+
 D_e(\omega B_\beta-R_\beta)+
 D_d(\omega B_\alpha-R_\alpha)+
 (R_\gamma-\omega^{-1}B_\gamma).
\]
现在用两个恒等式
\[
 \omega B_j-R_j=V e^{-i\pi j},\qquad
 R_j-\omega^{-1}B_j=-V e^{i\pi j}.
\]
由于 \(e^{-i\pi\alpha}=-D_e\omega^2,\quad
 e^{-i\pi\beta}=-D_d\omega^2,\quad
 e^{i\pi\gamma}=-D_dD_e\omega^2\)，总和就是
\[
 \boxed{D_dD_e\omega^2 V(1-1-1+1)=0.}
\]
上述等式对复数 \(d,e\) 是亚纯恒等式。在正整数上它只用到两种奇偶性。单独一行可以有四阶维数极点。例如 \(d=e=l=1\) 时 \(\alpha=\beta=2b,\gamma=1-2b\)，\(G=O(b^{-5})\)，乘上正弦为 \(O(b^{-4})\)。因此第五斜率不能事先按“极点太低”删去。

## 5．张量分子与任意阶展开

在固定正 \(t,u,v\) 上，三个正核都在零源附近解析。比如单虚泡的比例积分，分母各正系数在小复邻域内仍有一致正的实部下界。对全虚核也可直接用 \(\rho\) 表示。源邻域无需对无界的三个参数一致。先生成每个有限阶的导数，再作该项的 Mellin 积分和亚纯延拓，收敛域的构造见[留数匹配](05_matching.md)。

\(q^\mu,r^\mu\) 由 \(-\tfrac12\partial_{\xi_\mu},-\tfrac12\partial_{\eta_\mu}\) 生成。显式展开有
\[
\begin{aligned}
 X&=tu s_{N5}+\epsilon_5(2tN\cdot\xi+\xi^2)+2u h_5\cdot\xi,\\
 Y&=tv s_{N6}+\epsilon_6(2tN\cdot\eta+\eta^2)+2v h_6\cdot\eta,\\
 Z&=uv s_{56}-2\epsilon_6 u h_5\cdot(\xi-\eta)
       +2\epsilon_5 v h_6\cdot(\xi-\eta)-\epsilon_5\epsilon_6(\xi-\eta)^2 .
\end{aligned}
\]
每一项
\[
 u^i v^j\partial_X^a\partial_Y^{a'}\partial_Z^c K
\]
相对其公共张量的切口符号为
\(\epsilon_5^{a+c-i}\epsilon_6^{a'+c-j}\)。表中三个源式的七类单项逐个满足这个式子，乘积保持它。对三个独立不变量先微分，最后再限制到硬相空间。链式法则给出因子 \(t^{-a-a'}\)，并将**未归一化**的两个 Mellin 指数移到
\[
 d'=d+i-a-c,\qquad e'=e+j-a'-c .
\]
上面的符号恰好把 \(D_d,D_e\) 改为 \(D_{d'},D_{e'}\)。因此任意张量单项都重现第 4 节同一恒等式。原来的 \(1/\Gamma(d)\Gamma(e)\) 是共同的，不能用移位后的 Gamma 因子替代它。即使 \(d'\) 或 \(e'\) 为非正整数，未归一化公式在一般 \(b\) 下仍有定义。其余 Gamma 参数关于 \(b\) 的斜率是 \(1,2,-2,-3\)，母支路的相应斜率为 \(\pm4\)。

## 6．接触项与求和范围

有两种容易混淆的接触效应。

**硬壳展开失去一条支路分母。** 第 1 节的 \(j\ge1\) 项只有多项式，或高阶求导后为零。若还剩 \(h_6\cdot r\) 分母，取 \(N,h_6\) 为光锥基，固定 \(N\cdot q,N\cdot r\)，把两动量的共轭分量乘 \(\lambda^2\)，横向分量乘 \(\lambda\)。这是正伸缩与保时向 boost 的组合。三个二次传播子或切壳各给 \(\lambda^{-2}\)，\(h_6\cdot r\) 也齐次，母支路不动，分子拆为有限个齐次多项式。每一项的径向积分都无尺度，可在 1 处分割为两个相反的亚纯函数。两条支路都缺时任选共轭零向量即可。等价地，将缺失支路的初始幂延拓到零时，未归一化的每个移位积分在一般 \(b\) 处没有独立极点，原测度的 \(1/\Gamma(0)\) 给零。

**源重合或分子约掉传播子。** 源法按原图的高斯矩定义，高斯参数仍在正开域。不能通过只看非重合点的 Fourier 核来排除接触分布。可先在动量表示约去显式的 \(q^2,r^2,M^2\) 因子。与同名切壳相乘的项为零。未切二次传播子若被约去，留下的项也无尺度。以 \(q^2\) 被约去为例，换成 \(M,r\) 独立，固定 \(M\)，沿保 \(h_5\cdot r\) 的横向伸缩处理 \(r\)。剩下的 \(r^2\)、\(h_6\cdot r\) 齐次，\(h_5\cdot(M-r)\) 不变，\(M\) 的壳或传播子不变。约去 \(r^2\) 类同。若约去 \(M^2\)，固定 \(r\) 并保 \(N\cdot q\) 作同样伸缩，另一光锥轴取 \(h_5\)。若约去两条以上二次传播子，仍可用上述伸缩，或直接积分未受约束的横向多项式。该消去与在正参数表示带独立幂延拓、保留原 \(1/\Gamma\) 因子一致。起始于四胶子局域顶点的辅助边也按同样的多项式规则处理。

综上，同一前向收缩的七个非空切口在每个齐次阶相消。把上式应用到裸振幅需要在**同一前向图的硬坐标**中取 Taylor 系数。若逐切口固定各自反冲后的末态动量，系数会相差硬变量的全导数。[留数匹配](05_matching.md)给出换元和端点的处理。[因果轮廓论证](06b_causal.md)提供局部交叉检验。两条论证都不要求五种斜率在单图上先行退化。

标量相位、反射公式、张量移位和数值交叉检查见[复算程序](../src/cuts.py)。闭合时间路径的传播子用法可对照 [Caron-Huot，§3.4](https://arxiv.org/pdf/1007.3224#page=17)，共同变量下的切口求和可对照 [Sterman 与 Venkata，§3](https://arxiv.org/pdf/2309.13023#page=14)。这两篇文献不包含上面的七项正弦抵消公式。
