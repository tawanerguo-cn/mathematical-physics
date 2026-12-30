# 50f　同一反冲软臂上有两个测量点

考虑软臂 \(S-W_1-W_2-U_A\)。三叶为 \(U_N,U_A,U_B\)。母端在左，仍取 \(x=s_A w_A/w_N,\ y=s_B w_B/w_N,\ v=\sigma+x+y,\ \sigma=+1\)。侧别求和的计算也容许 \(\sigma=-1\)。第 46d 节的双频率式是对两根不同反冲臂给出的。两点共用一根臂时，沿两条标记分别作频率变换会多出部分和为零的区域。下面改为先积 \(v\)，然后只变形一个复变量的轮廓。

**结果。** 对[第 50 节](50_shared_routes.md)的 AA 接法，在固定母时间及硬变量正内点，删去最终无尺度的接触项后，四向和与全部软侧别之和在普通权下满足
\[
                        \mathcal S_{AA}=O(b^{-1}).                 \tag{50f.1}
\]
这里保留真实 QCD 分子及任意有限阶的角 Taylor 项。结合[第 47 节](47_hard_six.md)的四重硬上界，整组留数为 \(O(b^{-5})\)。

## 50f.1　从正网络到有序比例

删去测量线后，沿 \(S\) 到 \(U_A\) 的总电阻为 \(1/(\rho w_A)\)。令 \(r_i\) 为到达 \(W_i\) 的长度占比，并设
\[
      r_i=\frac{t_i w_A}{1+t_i w_A},\qquad 0<t_1<t_2,\qquad
      v_i=v+t_i x,\qquad u_{W_i}=\frac{w_N v_i}{1+t_iw_A}.
\]
这两个 \(r_i\) 与角变量 \(r\) 无关。若 \(S\) 与 \(U_A\) 同号，两个 \(W_i\) 只许与它们同号。若相反，变号点在三段中的任一段。中心至少经一条同号路径接到同号叶。固定 \(\sigma=+\)，\(S=+\) 有 \(2(1+3)=8\) 项，\(S=-\) 有 \(2+3=5\) 项。调节叶权和 \(t_1,t_2\) 即可实现这 13 个开符号区。两种标记次序各按相应的有序区计算。

三个长度分数的 Jacobian 用 \(dr_1\,dr_2\)。各自的 \((1+t_iw_A)^{-2}\) 同两个二价点的电势幂相消。用 \(f_i=|v_i|\tilde f_i,\ \tau_i f_i=-v_i\tilde f_i\)。两个点还共享一段非零电阻。其接地 Green 元为
\[
 \begin{aligned}
 D_{W_1 W_2}
  &=\frac{(1-r_1)(1-r_2)}{\rho}
                 +\frac{r_1(1-r_2)}{\rho w_A}\\
  &=\frac{1+t_1}{\rho(1+t_1w_A)(1+t_2w_A)} .
 \end{aligned}                                                    \tag{50f.2}
\]
第一项是给定中心电势后两点条件均值的协方差，第二项是两头给定的一段链自身的协方差。也可直接解三点的 Kirchhoff 方程。按 (46d.4) 的变量，交叉源相应多出 \(1+t_1\)，即
\[
        -\frac{T_N^2}{\rho'}(1+t_1)\tilde f_1\tilde f_2
                                  \,2n_{r1}\cdot n_{r2}.
\]
它从正次角阶开始。首层线性源为
\(-T_N (U+V)\sum_i \tilde f_i(1+\xi t_i)\)，\(\xi=U/(U+V)\)。两项都用 \(\xi\)。

沿用[式 (46d.5)](46d_ww.md) 的单项记号。令 \(M=M_1+M_2,\ m=m_1+m_2,\ j=j_1+j_2,\ q=q_A+q_B\)，交叉源次数为 \(\ell\)，其中 \(\ell_1\) 次取了 \(t_1\)，\(0\le\ell_1\le\ell\)。有
\[
 \begin{gathered}
  e_A=i_A-q_A\ge0,\quad e_B=i_B-q_B\ge0,\\
  M_1-m_1-j_1\ge\ell-\ell_1,\quad M_2-m_2-j_2\ge\ell,\\
  p+M-2\ell-u_B-j+\ell_1\ge i_B+m,\qquad
  p+M-2\ell-u_A\ge i_A+m .
 \end{gathered}                                                   \tag{50f.3}
\]
第一行用第 43.2 节的指标链证明。两种线性测量源中，含 \(t_i\) 的因子都不含 \(y,V\)。交叉源先扣去 \(2\ell\) 份测量能量，而线性源只需提供 \(j-\ell_1\) 个时间比。故最后一行仍成立。所有显式测量动量均保留为 \(-v_i\tilde f_i n_{ri}\)。

置 \(\lambda_i=2b+\zeta_i,\ \Lambda=\lambda_1+\lambda_2,\ L_c=cb+\zeta_1+\zeta_2\)，并定义
\[
 \begin{gathered}
 \alpha=b+e_A,\qquad \beta=b+e_B,\qquad
 \mu_i=m_i+\lambda_i,\quad E_i=2+M_i+\lambda_i,\quad a_i=j_i+1,\\
 \chi=-1+q+u_A+u_B-p-M+\ell-L_6,\quad
 P_i=1+q_i+u_i-\chi,\quad R_g=-1+2b+p-\ell-\chi .
 \end{gathered}                                                    \tag{50f.4}
\]
\(i\) 在 \(P_i\) 中指叶 \(A,B\)，在 \(a_i,E_i,\mu_i\) 中指测量线 1、2。按 (46d.8)，软积分除共同相位和硬幂外为
\[
 \begin{split}
 &\Gamma(E_1)\Gamma(E_2)\Gamma(\chi)\Gamma(R_g)\ i^{i_A+i_B}\\
 &\quad\times
  \int_0^1 \xi^{P_A-1}(1-\xi)^{P_B-1}\,d\xi
  \int_{0<t_1<t_2}\prod_{i=1,2}\frac{t_i^{a_i-1}dt_i}{(1+\xi t_i)^{E_i}}\,
       I(t_1,t_2).
 \end{split}                                                      \tag{50f.5}
\]
测量交叉项的 \(T_N^2\) 仍与两份 \(\tilde f_i\) 的重标抵消。软动量总次数满足 \(r_s\ge3+2q\)，按第 46d.3 节由三个软顶点计数。故母时间次数 \(R_t=r_s-q+L_8\)，\(R_g-R_t\) 为非负整数，首行四个 Gamma 至多由 \(\chi\) 贡献一个简单极点。记下 (50f.3) 的三个推论，下标 0 表示普通权下取 \(b=0\)：
\[
 \begin{aligned}
     (P_A)_0&\ge a_1+a_2+e_B+m+\ell-\ell_1,\\
     (P_B)_0&\ge 2+e_A+m+\ell,\\
      (E_i-a_i)_0&\ge 1+m_i.
 \end{aligned}                                                    \tag{50f.6}
\]

## 50f.2　把十三个区化成两个正积分

置 \(H_c(w)=(0^+-iw)^{c-1},\ D_c=-i H_c\)，
\(F_i(w)=(-w)_+^{\mu_i}+(-1)^{m_i}w_+^{\mu_i}\)。有符号部分是
\[
 I=\int_{\mathbb R^2}D_\alpha(x)D_\beta(y)H_b(v)
                    F_1(v+t_1x)F_2(v+t_2x)\,dx\,dy .
 \tag{50f.7}
\]
为免与角对数混淆，以 \(L_*\) 表示以下局部指数：
\[
    L_*=\alpha+b+\mu_1+\mu_2=e_A+m+L_6,\qquad
    \gamma=1-\beta-L_*=1-e_A-e_B-m-L_7 .
\]
先固定 \(0<t_1<t_2\)，可取五个指数 \(\alpha,\beta,b,\mu_1,\mu_2\) 为独立的正实数且总和小于 1。允许 \(\mu_i\) 稍负，只要 \(\mu_i>-1,\ 0<L_*,\beta,\gamma<1\) 且 \(\alpha,b>0\)。下列分段给出这个区域的绝对收敛证明。整数 \(m_i\) 先只决定有向符号，最终再代回 (50f.4)。

取 \(x=Xv,\ y=(1-X)v-\sigma,\ v=\varepsilon r_0\)，\(\varepsilon=\pm1,\ r_0>0\)。面积因子是 \(r_0\)。对固定 \(X\ne1\)，先将 \(r_0\) 乘 \(|1-X|\)。记 \(d=\varepsilon\operatorname{sgn}(1-X)\)，则径向核为
\[
 \begin{aligned}
 \int_0^\infty u^{L_*-1}H_\beta(du-\sigma)\,du
  =e^{i\pi dL_*/2-i\pi\sigma\gamma/2}
                \frac{\Gamma(L_*)\Gamma(\gamma)}{\Gamma(1-\beta)}.
 \end{aligned}\tag{50f.8}
\]
当 \(d=-\sigma\) 时为一个 Beta 积分。当 \(d=\sigma\) 时，在 1 处分段，等于
\(e^{-i\pi d(1-\beta)/2}\mathrm B(L_*,\beta)
+e^{i\pi d(1-\beta)/2}\mathrm B(\gamma,\beta)\)。用反射公式即得 (50f.8)。以绝对值作同样分段即可检验 \(0,1,\infty\) 三端。

去掉 \(-2(-i)^m e^{-i\pi\sigma\gamma/2}\Gamma(L_*)\Gamma(\gamma)/\Gamma(1-\beta)\) 后，余下 \(X\) 积分的正权为
\[
 g(X)=|X|^{\alpha-1}|1-X|^{-L_*}
             \prod_i |1+t_iX|^{\mu_i}.
\]
在无穷端，\(g(X)=O(|X|^{-1-b})\)。取 \(\varepsilon=\pm1\) 的和，由 (50f.8) 得到下列乘数，\(J=\{i:1+t_iX<0\}\)，\(m_J=\sum_{i\in J}m_i,\ \Lambda_J=\sum_{i\in J}\lambda_i\)：
\[
 c(X)=
 \begin{cases}
 (-1)^{m_J}\cos\pi(\alpha+\Lambda/2),&X<0,\\
 -\cos(\pi\Lambda/2),&0<X<1,\\
 -\cos\pi(L_*-\Lambda/2),&X>1 .
 \end{cases}\tag{50f.9}
\]
具体地，两个相位之和在去掉 \(2(-i)^m\) 后为
\(\cos\{\pi[(1-\alpha)\operatorname{sgn}X+1-b+L_*\operatorname{sgn}(1-X)-m]/2\}\)。
另乘 \((-1)^{m_J}\) 即得上表。

现在在上半平面闭合
\[
       g_+(Z)=Z^{\alpha-1}(1-Z)^{-L_*}
                    \prod_i (1+t_i Z)^{\mu_i}
\]
的主支。所有小圆贡献和大圆贡献都为零。对初始实指数，\(-\operatorname{Re}(e^{-i\pi\Lambda/2}g_+)\) 的积分为零，且在 \(X>0\) 恰好等于 \(c(X)g(X)\)。复指数时用上下两支的半和延拓。负半轴上，减去该零积分后，\(g(X)\) 的乘数为
\[
 (-1)^{m_J}
   [\cos\pi(\alpha+\Lambda/2)-\cos\pi(\alpha+\Lambda_J-\Lambda/2)]
 =-2(-1)^{m_J}\sin\pi(\alpha+\Lambda_J/2)
                              \sin(\pi(\Lambda-\Lambda_J)/2).
\]
特别地，\(J=\{1,2\}\) 的整段消失。记
\[
     K_0=\int_0^{1/t_2}g(-X)dX,\qquad
     K_2=\int_{1/t_2}^{1/t_1}g(-X)dX .
\]
得到
\[
 \begin{aligned}
 I={}&4(-i)^m e^{-i\pi\sigma\gamma/2}
       \frac{\Gamma(L_*)\Gamma(\gamma)}{\Gamma(1-\beta)}
       \Big[
          \sin(\pi\alpha)\sin(\pi\Lambda/2)K_0\\
      &\hspace{35mm}
       +(-1)^{m_2}\sin\pi(\alpha+\lambda_2/2)
                            \sin(\pi\lambda_1/2)K_2\Big].
 \end{aligned}                                                     \tag{50f.10}
\]
在普通权上每一个正积分的前因子都含两个一次正弦零点。它们尚未包括 \(K_0,K_2\) 的端点效应。推导只对 \(v\) 的符号和完整实轴使用了轮廓，未对其余硬张量作共轭。

## 50f.3　只剩一个危险的联合端点

在 (50f.5) 中把两个 \(K\) 各自连同 \(\xi,t_i\) 一起积分。令 \(X=\xi h_0,\ s_i=\xi t_i\)，其中 \(h_0>0\) 只是积分变量，和 \(h=1+b\) 无关。置
\[
 K=P_A+\alpha-a_1-a_2=K_{\rm int}+L_7,\qquad
 K_{\rm int}\ge e_A+e_B+m+\ell-\ell_1.
\]
两份积分都成为
\[
 \int_0^1 \xi^K(1-\xi)^{P_B-1}d\log\xi
 \int_0^\infty h_0^\alpha(1+\xi h_0)^{-L_*}\,
                         J_\epsilon(h_0)\,d\log h_0 ,
 \tag{50f.11}
\]
其中
\[
 \begin{split}
 J_\epsilon(h_0)&=\int_{\mathcal D_\epsilon}
           \prod_{i=1,2}\frac{s_i^{a_i-1}|1-h_0s_i|^{\mu_i}}
                                 {(1+s_i)^{E_i}}\,ds_i ,\\
 \mathcal D_0&=\{0<s_1<s_2<1/h_0\},\qquad
 \mathcal D_2=\{0<s_1<1/h_0<s_2\}.
 \end{split}
\]
下面的界允许各参数在物理点附近有小的复扰动，指数出现在大小估计中时都取实部。

**先排除 \(K_{\rm int}=0\)。** 此时必有 \(m_1=m_2=e_A=e_B=0\)。固定 (50f.4) 的所有其它整数、硬张量和带源多项式中除 \(i_B\) 外的次数。\(K\) 不随 \(i_B\) 改变。(50f.3) 给 \(q_B\le i_B\le q_B+K_{\rm int}-e_A-m-\ell+\ell_1\)，故本组唯一可能的 \(y\) 次数是 \(q_B\)。在源多项式中可令 \(y=-\sigma\)，再除以 \((-\sigma)^{q_B}\) 读出原系数。

在这个值，\(v=x\)。按 (43.3)–(43.5)，每个 \(k_A\) 指标的线性源都含 \(x\)，与别的叶端配对的度规也含 \(x\)，而 \(G_{AA}=0\)。两条测量线的叶端导数都带 \(x(1+t_i)\)。要取 \(x^{q_A}\)，若 \(q_A>0\)，单是强制分子 \((k_A^2)^{q_A}\) 就需要 \(2q_A\) 份 \(x\)，不可能。若 \(q_A=0\)，所有含 \(k_A\) 的分子项都消失。因 \(m_2=0\)，在靠近 \(U_A\) 的 \(W_2\) 处三个有向动量 \(k_A,\tau_2 f_2 n_{r2}\) 及其和同时为零。三胶子和鬼顶点、夸克线动量分子或四胶子收缩所补的逆传播子均为零。

这里保留 \(W_2\) 邻段本身的有向动量作分子，切线壳位移包含在软源内。先在生成源的多项式中取各次数，再作方向收缩。若某个 \(x^r y^s\) 项在指标链计数中用到了 \(n_A^2=n_B^2=0\)，该项原本已为零。以上代入没有把其它 \(y\) 次数的非零积分拿来相消。因此整个 \(K_{\rm int}=0\) 组在积分前就消失。

**\(h_0\) 的零端。** 现在 \(K_{\rm int}\ge1\)。由 (50f.6)，当 \(0<h_0<1/2\) 时
\[
 J_0(h_0)=J_0(0)+O(h_0^\eta),\qquad J_2(h_0)=O(h_0^\eta)
\]
对某个 \(\eta>0\) 一致成立。具体地，在 \(s_i<1/(2h_0)\) 用
\(|(1-h_0 s_i)^{\mu_i}-1|\le C(h_0s_i)^\eta\)。其余区令 \(s_i=y_i/h_0\)，给出 \(h_0^{E_i-a_i}\) 及在 \(y_i=1\) 可积的幂。无穷端由 \(\Re(E_i-a_i-\mu_i)>0\) 控制。排序只缩小绝对积分域。\(J_0(0)\) 是 \(0<s_1<s_2\) 上不含测量因子的收敛积分。于是只有 \(K_0\) 那一项可能在 \(\alpha=0\) 有一份简单极点。它的系数含 \(\sin(\pi\alpha)\)，故乘积在这里正则。

**无穷端和比例端。** 当 \(h_0>2\)，同样的伸缩给
\[
 |J_0|\le C h_0^{-a_1-a_2},\qquad
 |J_2|\le C h_0^{-a_1+\Re\mu_2}.
\]
第二个估计在 \(s_2\in(1/h_0,2/h_0)\) 单独用 \(s_2 h_0\) 作变量，在余下半轴用 \((h_0s_2)^{\Re\mu_2}\) 作上界。以 \(H_0=\alpha-a_1-a_2\) 或 \(H_2=\alpha-a_1+\mu_2\) 记两条无穷轴的次数。两种情形在参数原点均有
\[
       \Re(K-H_i)>0,\qquad \Re(L_*-H_i)>0 .
\]
最紧的是 \(K-H_2=P_A-a_2-\mu_2\) 和
\(L_*-H_2=a_1+b+\mu_1\)，其整数部分至少 1。在 \(h_0=1/\xi\) 处分开即可得一致绝对收敛。\(1-\xi=0\) 由 \(P_B\) 控制。故没有来自 \(\xi\) 与 \(h_0\) 共同变化的额外极点。

**合并计数。** 在普通权上 \(\Gamma(L_*)\) 只可能在 \(e_A+m=0\) 时产生一重。若如此，
\[
 \frac{\Gamma(\gamma)}{\Gamma(1-\beta)}
       =\frac{\Gamma(1-e_B-L_7)}{\Gamma(1-e_B-b)}
\]
在该直线上有界。若 \(e_A+m>0\)，则 \(\Gamma(L_*)\) 有界，余下 Gamma 比至多一重。故 (50f.10) 中 Gamma 乘积至多一重。两正弦因子和 (50f.11) 合在一起至少留一个一次零点。再计入 (50f.5) 的 \(\Gamma(\chi)\) 至多一重，即得 (50f.1)。此论证只需普通权直线上的重数界，未声称对任意两条测量幂同时存在两个独立零点。

## 50f.4　复核与限制

[复算程序](../src/same_arm.py)先在九组有理电阻上解三点方程，独立核对 (50f.2)。再对五个 \(X\) 区间分别积分。对每段直接用 \(d=\pm1\) 的径向原式，在实际各符号区逐项相加，不用轮廓关系。将结果同 (50f.10) 的两段积分比较。三组不同的指数和长度比、两种母端侧别及五组奇偶次数，共 30 项，均覆盖 13 个非空着色，相对差均小于 \(10^{-36}\)。[记录](../results/same_arm.json)保存输入与各区间的积分。两种算法共用了有限区间的正权积分；该数值检验直接针对相位和轮廓约分。物理幂与全部高阶后继的界由上面的端点证明给出。

推导先在一般边幂下匹配正参数图。物理幂下同臂比例有序，若还保留中段独立幂 \(\nu\)，会多出 \((t_2-t_1)^{\nu-1}\)。在两段测量零点同时到达时，须在退幂之前处理该角落，见[第 50 节](50_shared_routes.md)。从一般测量幂限制到普通权在一般 \(b\) 下进行。
