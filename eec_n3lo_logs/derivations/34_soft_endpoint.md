# 34　测量软腿插在 Y 形软树上时的切口和

[第 6 节](06_cuts.md)的三叶软树有七个非空切口，保留两个未测支路的分母时各项相消。若把一条测量软腿接在纯软边上，这个结论会改变。测量腿的接收顶点必须留在指定一侧。下面算出这一侧别限制下的**标量齐次核**，包括两种本质不同的插入位置和母支路的两种侧别。

结论是两种插入位置的和都非零。母支路从左换到右，首个 Laurent 极点的系数不变，次一级起相位有别。这里固定测量腿从左向右，省去共同的硬因子，尚未对物理分子或其他图求和。

## 34.1　对象、相位与结果

取三个不同的未来光状方向 \(n,n_A,n_B\)，对应叶端 \(N,A,B\)，中心为 \(S\)。选 \(J=N,A,B\) 之一，把 \(SJ\) 分成 \(SW,WJ\)。测量腿 \(p=f n,\ f>0\) 从左流入右侧的 \(W\)，其余四条软边按 [式 (18.1)](18_tree_causal.md) 处理。\(W\) 固定在右，\(N\) 的侧别固定为 \(\sigma=\pm1\)，对 \(A,B,S\) 的侧别求和。记左为 \(+1\)，右为 \(-1\)。三条叶端动量 \(k_i\) 均以从叶流入软图为正，故 \(\sum_i k_i=-p\)。

记
\[
 H=D/2=2+b,\quad h=1+b,\quad
 a=2n\cdot n_A,\quad c=2n\cdot n_B,\quad d_{AB}=2n_A\cdot n_B .
\]
固定 \(t_N>0\)，取叶端源 \(y_i=t_i n_i\)，其中 \(n_N=n\)。原始 Fourier 因子使用 \(\exp(2i\sum_i y_i\cdot k_i)\)。叶端与虚长度按侧别共同旋转，\(p\) 始终是实的正能外线。对 \(t_A,t_B,f\) 分别取幂 \(d,g,\eta\)，均用对数测度。物理首层取 \(d=g=1,\ \eta=2h\)，最后一个指数对应测量能量权 \(2h+1\) 已被共线支路用去一次 \(f\) 的情形。

设 \(\mathcal S_J^\sigma\) 为按下式加权的和。提出两个独立软动量的公共因子 \((4\pi)^{-D}\)，保留的每项乘子为
\[
 s_A s_B s_S\,\exp\!\left[\frac{i\pi}2(s_A d+s_B g)\right]\Phi_s,\qquad
 \Phi_s=\prod_{e\ {\rm 未切}}[-is_e e^{i\pi s_e\nu_e}]
         \prod_C(is_C e^{-i\pi b s_C})^{d_C-1}.
 \tag{34.1}
\]
\(C\) 是四条软边中的单色分量，\(d_C\) 只数 \(N,A,B\) 中的叶端。先取软边幂 \(\nu_e=1\)，需要独立调节的 \(SW\) 边见第 34.3 节。没有叶端的分量要求正能流之和为零，若含 \(W\) 还多一条正能流入，故只须保留每个分量都接到叶端的着色。

(34.1) 采用[第 19 节](19_tree_mellin.md)的时间 Mellin 规范。它**不含**固定 \(W,N\) 的顶点因子或把两个支路分母写成时间积分时的共同常数。例如在单位幂下，按第 6 节先积硬虚度，令 \(k_i\) 从未测叶流入软树，该支路给 \(s_i/(2n_i\cdot k_i+i0)\) 乘相应软传播子。写成正实时间积分，每支再给 \(-i\)，旋转后另给 \(e^{i\pi s_i/2}\)。故若把这两份 \(-i\) 也计入，下面的和须整体乘 \(-1\)。固定 \(W\) 的顶点换侧号 \(s_W=-1\) 若也计入，再乘一次 \(-1\)。这样可以区分整体约定与各切口的相对号。

按 \(s_As_Bs_S\) 排列，全部非空着色为

| 插入臂 | \(N\) 在左 | \(N\) 在右 |
|---|---|---|
| \(N\) | LRR、RLR、RRR | LLL、LLR、LRL、LRR、RLL、RLR、RRR |
| \(A\) | LRR、RLL、RLR、RRL、RRR | LLR、LRR、RLL、RLR、RRR |

\(B\) 臂交换 \(A,B\) 即可。表中“非空”只按连通性计，某些着色的完整能量积分仍可无尺度。

取物理首层参数，本文得到
\[
 \boxed{\begin{aligned}
 \mathcal S_N^+ &=\frac{i\pi}{60\,ac}\,b^{-3}+O(b^{-2}),\\
 \mathcal S_A^+=\mathcal S_B^+
       &=-\frac{i\pi}{240\,ac}\,b^{-4}+O(b^{-3}),\\
 \mathcal S_J^-&=e^{-4i\pi b}\mathcal S_J^+ .
 \end{aligned}} \tag{34.2}
\]
第一行与第二行的首极是纯虚的，故若取实部，须展开到下一阶。第 34.5 节给出实部及母支路长度积分。

## 34.2　固定测量顶点给出的半空间

删去外线 \(p\) 后，\(W\) 是二价内点。以[第 19b 节](19b_harmonic.md)的正电阻 \(\ell_e\) 描述全图。取叶端边值 \((\sigma,s_A,s_B)\)，正图调和延拓记为 \(u\)，从叶端到内点的调和矩阵记作 \(\mathcal H\)。允许区域满足 \(u_W<0\)，而 \(s_S=\operatorname{sign}u_S\)。

先说明 \(p\) 如何进入换元。用第 19b 节的带号网络，记其调和矩阵为 \(\mathcal H_\beta\)，令 \(q=1/u\)。内部 Laplacian 的合同关系给出
\[
 (\mathcal H_\beta)_{Wi}=q_W \mathcal H_{Wi}s_i .
\]
在 \(W\) 的流出约定下，固定跨边的关联列是 \(-\mathbf e_W\)。未测跨边完成平方以后，该列给线性源
\(-\sum_i s_i(\mathcal H_\beta)_{Wi} y_i=|q_W|\sum_i\mathcal H_{Wi}y_i\)。
这也可从 (19b.2) 的分块消元读出，先对未切图作调和延拓，再加跨边的 Schur 补。与该列自身相乘的项带 \(p^2=0\)。因此测量能量积分为
\[
 \int_0^\infty f^\eta
 e^{-f Z_W/|u_W|}\,d\log f
 =\Gamma(\eta)|u_W|^\eta Z_W^{-\eta},
 \qquad Z_W=\mathcal H_{WA}t_A a+\mathcal H_{WB}t_B c .
\]
因为 \(n^2=0\)，没有一项正比于 \(t_N\)。原来的 \(W\) 权为 \(|u_W|^{-2}\)。合并后得到 \(\Gamma(\eta)(-u_W)_+^{\eta-2}Z_W^{-\eta}\)，其中 \(x_+^\mu=\mathbf1_{x>0}x^\mu\)，未除以 Gamma 函数。若 \(SW\) 的幂为 \(\nu\)，则指数 \(\eta-2\) 改为 \(\eta-1-\nu\)。

将三臂的总正电阻写成 \(l_i=1/(\rho w_i)\)，\(\sum_i w_i=1\)，并置
\[
 \theta=\ell_{SW}/l_J,\qquad
 \frac{\theta}{1-\theta}=t w_J,\qquad
 u_S=\sum_i s_iw_i,\qquad
 u_W=\frac{u_S+t w_Js_J}{1+t w_J}.
\]
有 \(\mathcal H_{Wi}=(w_i+t w_J\mathbf1_{i=J})/(1+t w_J)\)。树补多项式为 \(l_N l_A l_B\rho\)，叶端间的有效电导为 \(\rho w_iw_j\)。单位幂下，分臂多出的长度和比例测度为 \(l_J\theta(1-\theta)d\log t\)。其中 \((1+t w_J)^{-2}\) 与 \(W\) 权及 \(Z_W^{-\eta}\) 给出的因子恰好抵消。

取
\[
 \begin{gathered}
 x=w_A/w_N,\quad y=w_B/w_N,\qquad
 U=x a t_A/t_N,\quad V=y c t_B/t_N,\quad
 \rho'=\rho w_N^2t_N^2,\\
 \alpha=1+b-d,\quad \beta=1+b-g,\quad r_0=\alpha+\beta,\quad
 \mu=\eta-2,\quad \chi=d+g-\eta-2b,\\
 \gamma=1-r_0-b-\mu=1-b+\chi,\qquad \Lambda=b+\mu.
 \end{gathered}
 \tag{34.3}
\]
这组对数换元的 Jacobian 绝对值为 1。所有单独的 \(w_N\) 幂消失。积掉 \(\rho'\) 得
\(\Gamma(2b)[U+V+d_{AB}UV/(ac)]^{-2b}\)。
由 \(Z_W\) 剩下的因子在 \(J=N\) 时为 \((U+V)^{-\eta}\)，在 \(J=A\) 时为 \(((1+t)U+V)^{-\eta}\)。令 \(r=U/(U+V)\)，再积 \(U+V\)，提出公共量
\[
 \mathcal Q=t_N^{-(2b-\chi)}a^{-d}c^{-g}
 \left(\frac{ac}{d_{AB}}\right)^\chi
 \Gamma(\eta)\Gamma(\chi)\Gamma(2b-\chi).
 \tag{34.4}
\]
余下的时间比积分是
\[
 B_N(t)=\mathrm B(d-\chi,g-\chi),\qquad
 B_A(t)=\int_0^1 r^{d-\chi-1}(1-r)^{g-\chi-1}
                (1+tr)^{-\eta}\,dr .
\]
这两步的初始条件为 \(0<\chi<2b,\ d,g>\chi\)。以下写实参数的不等式，严格的条件都容许实部在邻域内变化。

把 \(x,y\) 分别乘 \(s_A,s_B\)，以下用 \(x,y\) 表示有符号的新变量。置
\[
 v=\sigma+x+y,\qquad
 v_N'=v+t\sigma,\qquad v_A'=v+t x,\qquad
 D_\alpha(x)=\operatorname{sign}(x)e^{-i\pi\alpha\operatorname{sign}(x)/2}|x|^{\alpha-1}.
\]
由 (19b.7) 或直接按 (34.1) 计边，单位幂的相位为
\[
 i\sigma e^{-i\pi\sigma b/2}\;
 s_A s_B e^{-i\pi(\alpha s_A+\beta s_B)/2}
 e^{-i\pi(b-1)s_S/2}.
\]
这里要去掉 (19b.7) 左端包含的固定号 \(s_W\)。因此
\[
 \mathcal S_J^\sigma=
 \mathcal Q\,i\sigma e^{-i\pi\sigma b/2}
 \int_0^\infty B_J(t)\,dt
 \int_{\mathbb R^2}D_\alpha(x)D_\beta(y)
 (0^+-iv)^{b-1}(-v_J')_+^\mu\,dx\,dy .
 \tag{34.5}
\]
每个着色对应其中一个符号区。与只翻转未测叶的证明相比，这里多出一个只能取 \(v_J'<0\) 的条件。该条件来自固定测量线的流向。对 \(N\) 臂的 \(\sigma=-1\)，(34.5) 按下一节的独立谱幂限制理解。

## 34.3　插在 \(N\) 臂

令 \(q=x+y\)。当 \(0<\alpha,\beta,\ r_0<1\) 时，两条有符号幂的卷积是
\[
 \int_{\mathbb R}D_\alpha(x)D_\beta(q-x)\,dx
 =-\frac{2\pi\Gamma(1-r_0)}
         {\Gamma(1-\alpha)\Gamma(1-\beta)}
     (0^+-iq)^{r_0-1}.
 \tag{34.6}
\]
例如 \(q>0\) 时在 \(0,q\) 处分段，三段除去共同的 \(q^{r_0-1}\) 后给
\(\mathrm B(\alpha,1-r_0),\mathrm B(\alpha,\beta),\mathrm B(\beta,1-r_0)\)
乘各自符号相位。用反射公式即得 (34.6)，\(q<0\) 取共轭。

**\(N\) 在左。** 这时只能 \(v=1+q<0\)。先作
\(\int_0^{-v}(-v-t)^\mu dt=(-v)^{\mu+1}/(\eta-1)\)。
剩下 \(q<-1\) 的积分为 \(\mathrm B(1+\Lambda,\gamma-1)\) 乘固定相位。于是
\[
 \boxed{\displaystyle
 \mathcal S_N^+=
 i e^{i\pi r_0/2}\mathcal Q\,\mathrm B(d-\chi,g-\chi)
 \frac{2\pi\Gamma(1-r_0)\mathrm B(1+\Lambda,\gamma-1)}
 {(\eta-1)\Gamma(1-\alpha)\Gamma(1-\beta)} .}
 \tag{34.7}
\]
在 \(d=g=1,\ 0<b<1/4,\ 2-4b<\eta<2-3b\) 时，三项都有绝对收敛裕量。此处 \(\eta>1,\ 1+\Lambda>0,\ \gamma>1\)，且 (34.3) 后所需的条件均成立。

还有一个直接的相位检验。令 \(C_{RR}>0\) 为 \(s_A=s_B=-1\) 的无相位积分。在上述初始域，三个切口按 \(s_A s_B\) 分别为
\[
 RR:\ e^{i\pi b}C_{RR},\qquad
 LR,\ RL:\ -\frac{\mathrm B(b,1-2b)}{\mathrm B(b,b)}C_{RR}.
\]
这里两项的相对大小由 (34.6) 在负半轴的正测度分段直接得到。比值为 \(1/(2\cos\pi b)\)，故和为 \(i e^{i\pi b}\tan(\pi b)\,C_{RR}\)。这已经在绝对收敛域内排除了恒等相消。

**\(N\) 在右。** 此时 \(v=-1+q\)，条件为 \(t>v\)。若 \(v>0\)，固定单位幂的积分包含 \(\int_0^\infty u^\mu du\)，两端没有共同收敛带。为在原边幂下确定它，先将 \(SW\) 的幂取为 \(\nu\)，不论该线切开与否。重新作上节的换元，只需将 \(2b\) 这一径向 Gamma 参数改为 \(p_*=1+2b-\nu\)，相应取 \(\chi=d+g-\eta-p_*\)，并将中心点绝对值指数 \(b-1\) 改为 \(b-\nu\)。分臂的 \(t\) 积分为
\[
 \frac{1}{\Gamma(\nu)}\int_{\max(0,v)}^\infty
 t^{\nu-1}(t-v)^{\eta-1-\nu}\,dt
 =
 \frac{|v|^{\eta-1}}{\Gamma(\nu)}
 \begin{cases}
  \mathrm B(\nu,1-\eta),&v<0,\\
  \mathrm B(\eta-\nu,1-\eta),&v>0 .
 \end{cases}
 \tag{34.8}
\]
各段相位在取极限前用原式 (34.1)。

例如 \(b=0.30,\ d=g=1,\ \nu=0.90,\ \eta=0.95\)。此时 \(p_*=0.70,\ \chi=0.35,\ r_0=0.60\)，且 \(\nu<\eta<1\)。去掉 \(t\) 后 \(v\) 的绝对值指数为 \(b-\nu+\eta-1=-0.65\)，大于 \(-1\)，加上 \(r_0\) 为负。由 (34.6) 的绝对值分段，\(q=0,1,\infty\) 都可积。故这里七项确有独立边幂的共同开收敛域。

在 \(v>0\) 的三项中，(34.8) 含 \(1/\Gamma(1-\nu)\)。其余 \(q\) 和能量积分在一般 \(b,\eta,d,g\) 下没有恒等钉在 \(\nu=1\) 的极点。特别是上述实参数中，继续到 \(\nu=1\) 后 \(v\) 的指数为 \(-0.75\)，其余端点仍有裕量。由此这三项的限制是零。对 \(v<0\)，(34.8) 留下 \((-v)^{\eta-1}/(1-\eta)\)。其符号与 \(N\) 在左时相反。

现在有 \(q<1\)。提出 (34.6) 在 \(q<0\) 的相位，所余积分是
\[
 \mathrm B(r_0,\gamma-1)-e^{-i\pi r_0}\mathrm B(r_0,1+\Lambda).
\]
除以 (34.7) 中的 \(\mathrm B(1+\Lambda,\gamma-1)\)，用 \(r_0+\Lambda+\gamma=1\) 和反射公式，得 \(-e^{i\pi\gamma}\)。再计入 \(t\) 积分的反号和 (34.5) 的前因子，得到
\[
 \mathcal S_N^-=-e^{i\pi(b+\gamma)}\mathcal S_N^+
             = e^{-i\pi(r_0+\mu)}\mathcal S_N^+ .
 \tag{34.9}
\]
这是在独立谱幂下先定义各个切口，再限制到单位幂的结果。

## 34.4　插在 \(A\) 臂

这一接法的 \(t\) 同时出现在 \(B_A(t)\) 和 \(v_A'\) 中。计算结果为
\[
 \boxed{\begin{split}
 \mathcal S_A^+
 &=i e^{i\pi r_0/2}\mathcal Q\,
   \frac{2\pi\,\Gamma(1+\mu)\Gamma(\gamma)}
        {\Gamma(1-\alpha)\Gamma(1-\beta)\Gamma(1-b)}\,I_A,\\
 I_A&=\int_0^\infty B_A(t)\,dt
       \int_0^1 z^{-\beta-\gamma}(1-z)^{-b}(t+z)^{-\alpha}\,dz,\\
 \mathcal S_A^-&=e^{-i\pi(r_0+\mu)}\mathcal S_A^+ .
 \end{split}} \tag{34.10}
\]
这里 \(z\) 只是一个积分变量。\(B\) 臂把 \(a,d,\alpha\) 与 \(c,g,\beta\) 对换。

**绝对收敛。** 取
\[
 b=0.10,\quad d=1,\quad g=1.05,\quad \eta=1.825 .
\]
有 \(\alpha=0.10,\ \beta=0.05,\ \mu=-0.175,\ \chi=0.025,\ \gamma=0.925\)。
令 \(L=\alpha+b+\mu=1-\beta-\gamma=0.025\)。所有以下估计在一个开邻域内成立。

在 (34.5) 内令 \(x=vw,\ y=v(1-w)-\sigma\)，Jacobian 绝对值为 \(|v|\)。给定 \(w\)，\(v\) 的符号由 \(v(1+tw)<0\) 确定。再令 \(u=|1-w|\,|v|\)。积分 \(u\) 时只遇到
\(u^{L-1}|1\pm u|^{\beta-1}\)，由 \(L,\beta,\gamma>0\) 可积。故内层的绝对值积分由常数乘
\[
 \int_{\mathbb R}|w|^{\alpha-1}|1+tw|^\mu |1-w|^{-L}\,dw
 =t^{-\alpha}\int_{\mathbb R}|w|^{\alpha-1}|1+w|^\mu
                                      |1-w/t|^{-L}\,dw
 \tag{34.11}
\]
控制。有限非零 \(t\) 时三处奇点可积，无穷远指数为 \(-1-b\)。当 \(t\to\infty\) 时，右端为 \(O(t^{-\alpha})\)。在 \(|w|\le t/2\) 用 \(\alpha+\mu<0\)，在其余区域按 \(t\) 伸缩，内层至多给 \(O(t^{\alpha+\mu})\)。当 \(t\to0\) 时，分开 \(|w|\le 2t\) 和其余部分，因 \(0<L<\alpha\)，右端为 \(O(1+t^{L-\alpha})\)，且 \(L-\alpha=b+\mu>-1\)。

\(B_A(t)\) 在零端有界，在无穷远为 \(O(t^{-d+\chi})\)。后者来自把 \(r\) 积分在 \(1/2\) 分开，在前半段令 \(r'=tr\)，用 \(\eta>d-\chi>0\)。因为 \(d+\alpha-\chi=1+b-\chi>1\)，完整的 \(t\) 积分收敛。这个论证同时控制两种 \(\sigma\) 的每个非空切口。这里允许 \(g\) 作独立 Mellin 参数很重要。若一开始固定 \(g=1\)，则 \(L=-\chi\)，\(L>0\) 和径向所需的 \(\chi>0\) 互相冲突。

**有符号的卷积。** 用
\(D_\alpha(x)=-i(0^+-ix)^{\alpha-1}\)。
令 \(u=-v_A'>0\)，于是 \(y=-u-\sigma-(1+t)x,\ v=-u-tx\)。暂把三个边值中的 \(0^+\) 同时换为 \(\epsilon>0\)。对 \(y,v\) 两个因子用 Feynman 参数 \(z\) 合并。除了 \(-1\) 和幂归一化，所余的 \(x\) 积分为
\[
 \int_{\mathbb R}
 \frac{dx}{(\epsilon-ix)^{1-\alpha}
 [\epsilon+i(u+\sigma z+(t+z)x)]^{2-b-\beta}} .
\]
记 \(D_*=2-\alpha-\beta-b\)。这个积分等于
\[
 \frac{2\pi\Gamma(D_*)}{\Gamma(1-\alpha)\Gamma(2-b-\beta)}
 (t+z)^{-\alpha}
 [\epsilon(1+t+z)+i(u+\sigma z)]^{-D_*}.
\]
把两个分母各写为正 Laplace 积分，\(x\) 的 Fourier 积分使第一份长度等于第二份的 \(t+z\) 倍，即得上式。也可在 \(x\) 上先加高斯再取极限，长度原点由 \(D_*>0\) 控制。这里实 \(\epsilon>0\) 时合并后积分次序可交换。在大的 \(u\) 上，分开 \(x\) 靠近 0、靠近 \(-(u+\sigma z)/(t+z)\) 和其余部分，第二处分母次数 \(2-b-\beta>1\)，给最慢的 \(O(u^{\alpha-1})\) 衰减，乘 \(u^\mu\) 后由 \(\alpha+\mu<0\) 控制。估计对固定 \(t>0\) 的所有 \(0<z<1\) 一致。

再积 \(u^\mu du\)，因为 \(D_*-1-\mu=\gamma>0\)，得到
\[
 e^{-i\pi(1+\mu)/2}\mathrm B(1+\mu,\gamma)
 [\epsilon(1+t+z)+i\sigma z]^{-\gamma}.
\]
这是正实 Beta 积分在右半平面中的延拓，常数项的实部始终严格正。令 \(\epsilon\downarrow0\)，右端的模由常数乘 \(z^{-\gamma}\) 控制。加上 Feynman 参数权 \(z^{-\beta}(1-z)^{-b}\) 后，由 \(1-\beta-\gamma=L>0\) 可积。原有的三个幂均为负实幂，平滑边值的模不超过未平滑的绝对值，故左端可用 (34.11)。合并各因子得到
\[
 -i\sigma\exp[-i\pi(\sigma b+1+\mu+\sigma\gamma)/2]
 =
 \begin{cases}
 i e^{i\pi r_0/2},&\sigma=+1,\\
 i e^{i\pi r_0/2}e^{-i\pi(r_0+\mu)},&\sigma=-1 .
 \end{cases}
\]
这就证明了 (34.10)，也验证了 \(N\) 的相位比不依赖于插入臂。

**回到物理幂。** (34.10) 中令 \(t=s/r\)。利用 \((s+rz)^{-\alpha}\le s^{-\alpha}\)，有
\[
 I_A\le
 \mathrm B(1-\alpha,\eta+\alpha-1)
 \mathrm B(d-\chi+\alpha-1,g-\chi)
 \mathrm B(1-\beta-\gamma,1-b).
 \tag{34.12}
\]
在上述初始点及 \(d=g=1,\ \eta=2+2b,\ 0<b<1/5\) 时，六个参数全为正。对任意这样的物理点，连接初始点和该点的线段仍满足这些仿射不等式。故 \(I_A\) 沿途是正且解析的，(34.4) 中显式 Gamma 因子的极点按亚纯恒等式处理。特别地，物理值没有因 \(g=1\) 而落在一个恒等零系数上。

这里的延拓也可由每个原始切口单独定义。在固定符号区内，回到第 19b 节式 (19b.3) 前的正变量，\(Z_W/|u_W|\) 是初始调和源加跨边正 Schur 补所得的正有理函数。各幂都乘在正多项式或其比值上。分开各正变量的两半轴，逐锥提出最低次，再作 Taylor 相减，给出联合亚纯延拓。上述严格收敛点保证任意小的独立边幂变动仍有收敛开邻域，因为有限个轴的次数对参数仿射且都严格为正。因此先固定单位边幂的计算确定了该限制面上的同一亚纯函数。第 34.3 节 \(N\) 在右的情形按 (34.8) 先留出 \(SW\) 的独立谱幂。这些说明针对切口和的限制，不要求在物理点逐项作普通积分。

## 34.5　首极、母线与复共轭

物理首层有
\[
 \alpha=\beta=b,\qquad \mu=2b,\qquad
 \chi=-4b,\qquad \Lambda=3b,\qquad \gamma=1-5b .
\]
因而 (34.4) 中的 \(\Gamma(\chi)\Gamma(2b-\chi)\) 首项是 \(-1/(24b^2)\)。在 (34.7) 中，\(\mathrm B(1+3b,-5b)\) 的首项为 \(-1/(5b)\)，其它 Beta 和 Gamma 因子在此处有有限非零极限。由此得到 (34.2) 的第一行。

对 \(A\) 臂可控制 (34.12) 丢掉的部分。用 \(t=s/r\) 后，替换 \((s+rz)^{-b}\) 为 \(s^{-b}\) 的误差满足
\[
 0\le\int_0^\infty [s^{-b}-(s+rz)^{-b}](1+s)^{-2-2b}\,ds
 \le \frac{(rz)^{1-b}}{1-b}.
\]
右边额外的 \(r,z\) 幂使两端都一致可积，故在 \(b\downarrow0\) 时
\[
 I_A=\mathrm B(1-b,1+3b)\mathrm B(5b,1+4b)
                   \mathrm B(4b,1-b)+O(1)
     =\frac{1}{20b^2}+O(b^{-1}).
\]
(34.10) 中 \(2\pi\) 以外的 Gamma 比趋于 1，即得 (34.2) 的第二行。这里 \(I_A\) 在零附近的亚纯性还可直接从 \(t=s/r\) 的正积分得到。把 \(r,z\) 在 \(1/2\) 分开，\(s\) 在 1 分开，只有 \(s+rz\) 的零端需要再按单项式大小分区。逐轴 Taylor 相减即可。

若沿 \(N\) 的母线长度为 \(\ell>0\)，位移为 \(\Delta>0\)，\(t_N=E\ell,\ E>0\)，且长度权为 \(d\ell\)，则
\[
 \int_0^\infty e^{-\ell\Delta}(E\ell)^{-(2b-\chi)}d\ell
 =E^{-(2b-\chi)}\Gamma(1-2b+\chi)\Delta^{2b-\chi-1}.
 \tag{34.13}
\]
在物理首层为 \(E^{-6b}\Gamma(1-6b)\Delta^{6b-1}\)。这一公共因子在 \(b=0\) 附近正则且非零。这里采用叶动量从 \(N\) 流出的约定，左侧分母为 \(\Delta+2E n\cdot k_N+i0\)，右侧为 \(\Delta-2E n\cdot k_N-i0\)。两者的实时间表示都给 \(+2i\ell E n\cdot k_N\)，分别旋转后均留下 \(e^{-\ell\Delta}\)。若写回母线传播子的 \(i\sigma\) 及该顶点的侧别号 \(\sigma\)，乘积为共同的 \(i\)。若反向接法还改动了别的硬传播子或位移，须另计该处的因子。

在 (34.1) 的规范下，对实 \(b\) 可把两种结果写成 \(i e^{i\pi b}R_J(b)\) 和 \(i e^{-3i\pi b}R_J(b)\)，其中 \(R_J\) 为同一个实亚纯函数。两者直接相加时首极同号。若另取实部，分别为 \(-\sin(\pi b)R_J\) 和 \(\sin(3\pi b)R_J\)，首个非零实极点都比 (34.2) 低一阶，其系数之比为 \(-3\)。判定完整图与共轭图的和时，仍须把共同复相位写回。

[独立复核程序](../src/soft_endpoint.py)按原着色统计虚线和虚圈相位，以有理电阻逐点比较测量源与 Schur 消元。对固定 \(t\)，\(N\) 臂按 \(q=0,-\sigma\) 分段，\(A\) 臂按 (34.11) 的 \(w=-1/t,0,1\) 分段；每段用 Beta 及 Gauss 超几何函数计算，和合并边值后的公式比较。[记录](../results/soft_endpoint.json)含 222 个有理网络、40 个固定 \(t\) 的比较及 \(N\) 臂物理幂的直接复核。运行命令为

~~~text
python -B src/soft_endpoint.py --out results
~~~

该计算说明，固定在共轭侧的软测量顶点会破坏原三叶树的标量零和。结论限于给定的软核、能量权与硬位移。它没有计算具体 QCD 张量分子，没有把此核与所有硬端点及重合极点匹配，也没有判定完整角谱的对数上界。
