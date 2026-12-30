# 40　最高味数谱的全部正对数列

沿用[第 7 节](07_highest_flavour.md)的 \(dz\) 谱、Born 归一化、\(a=\alpha_s(Q)/(2\pi)\)、\(f=T_Fn_f\)、\(d=2/3\)、\(L=\log z\)。记
\[
 F_{m,j;n}=[a^{m+1}C_F f^m z^n L^j]\,
             \frac{1}{\sigma_0}\frac{d\Sigma}{dz}.
\]
以下给出 \(m\ge j\ge1,\ n\ge-1\) 的有限求值法。它从第 7 节的带自旋衰变核直接计算，不需要先知道 NNLO 有限谱。常数列 \(j=0\) 还需要第 7 节式 (12) 的 \(H\)，不由本节给出。

记 \(\mathcal Z_{\le w}\) 为有理数和总权不超过 \(w\) 的多重 \(\zeta\) 值及其乘积的有理线性张成空间。权为指标之和，乘积的权相加。令 \(q=m-j\)，并令 \(g_n\) 是多项式
\[
                  -8+128z-528z^2+800z^3-400z^4
\]
的 \(z^n\) 系数。存在一个对所有幂次都相同的函数
\[
\begin{split}
 \mathcal V(\nu)&=
 \frac{\Gamma(1+\nu)^3}
      {\Gamma(1+3\nu)(1+2\nu)(1+3\nu)}
 {}_3F_2\left(\begin{matrix}1+\nu,1+\nu,1+2\nu\\
                 2+3\nu,2+2\nu\end{matrix};1\right)\\
 &=\zeta_2-6\zeta_3\nu+\frac{67}{4}\zeta_4\nu^2+O(\nu^3),
\end{split}
\]
使得
\[
 \boxed{\displaystyle
 \frac{F_{m,j;n}}{d^m\binom mj q!}
     -\frac{g_n}{d}[\nu^q]\mathcal V(\nu)
             \ \in\ \mathcal Z_{\le q+1}.} \tag{40.1}
\]
特别地，全部正对数系数的权至多 \(q+2\)，在 \(n=-1\) 和 \(n\ge5\) 时至多 \(q+1\)。这是显式表达式给出的上界，不要求不同权的常数线性独立。

## 1　将混合探测对的系数写成整条半轴上的矩

先求第 7 节式 (7) 的 \(C_{\rm PS}\)。设 \(A=1-t,\ D=1-zt\)，这里 \(D\) 只表示角分母。将 \(r\) 换为 \(h=r/W\)，再置 \(v=\lambda/(1-\lambda)=\rho x\)。则
\[
\begin{gathered}
 K=D-Ah,\quad W=\frac{t(1-z)}K,\quad r=hW,\quad
 \frac{dr}{dh}=\frac{t(1-z)D}{K^2},\\
 U=\frac{ztA}{D},\quad
 \rho=\frac{U}{W}=\frac{zAK}{(1-z)D},\qquad
 Ar\rho=\frac{z t A^2 h}{D},\\
 R=1+\rho x,\qquad d_x^2=(1-x)^2+4hx .
\end{gathered}
\]
实小角时 \(0<h<1\)。原式 (5) 中
\(\mu=U(1+x)/R,\ \sqrt\Delta=U d_x/R,\ u=AhUx/R,\ Q_r=r(1+1/R)\)。
将 \((4/3)AU G_\phi\) 中含根式的部分写为 \(B_1/d_x+B_3/d_x^3\)。逐项相乘得到
\[
\begin{split}
 B_1={}&2R(1+t^2)+2At r(R+1)+A^2r^2(R+2+R^{-1})
        +\frac{4r^2(R^2+R)}{hx}\\
      &+(4+2t)AhUx+U^2(4r^2 R+4rAhx+3A^2 h^2 x^2/R),\\
 B_3={}&-(1+x)\left(2A^2 hx R+4rA R^2+\frac{4 r^2 R^3}{hx}\right).
\end{split} \tag{40.2}
\]
以 \(\mathscr M_\nu\) 表示 \((\sin\pi\nu/\pi)\int_0^\infty x^{\nu-1}(\cdot)\,dx\)，两端按各自的幂展开减除后亚纯延拓。固定 \(N=n+1\ge0\)，以下公式中先在固定 \(t,h,x\) 处取 \(z^N\) 系数，再作这个矩
\[
\begin{split}
 [z^n]C_{\rm PS}={}&\frac32 e^{-5\nu/3}
   \int_0^1\!\!\int_0^1 t^{3+\nu}A^{2\nu}h^{1+\nu}\,
       \mathscr M_\nu [z^N]\left\{
 \frac{(1-z)^2 R^{-1-\nu}}{D^{1+\nu}K^3}
       \left(\frac{B_1}{d_x}+\frac{B_3}{d_x^3}\right)\right\}\,dt\,dh .
\end{split} \tag{40.3}
\]

**为何可以延到无穷。** 先保留 \((4/3)AU G_\phi\) 的全部项。对固定内点，\(0<x<2\) 就是第 7 节的内区，在 \(x=0\) 作一次常数减除即可。中区 \(2<x<1/(2\rho)\) 取 \(p=1/x,\ v=\rho x\)。按第 7.3.3 节的双级数，
\[
 R^{-1-\nu}\frac43 AU G_\phi
        =p\sum_{i,j\ge0}c_{ij} v^i p^j .
\]
这里常数 \(4/3\) 已计入 \(c_{ij}\)。各项在中区的 \(x\) 积分为
\[
 c_{ij}\rho^i
 \frac{(2\rho)^{-\nu-i+j+1}-2^{\nu+i-j-1}}{\nu+i-j-1}.
\]
首项乘回 \(\rho^\nu\) 后只含整数幂。第二项恰是把 \(x^{\nu+i-j-2}\) 从 2 积到无穷的延拓值。因 \(|p|,|v|\le1/2\) 严格位于双级数的共同收敛盘内，两端的和可分开。对固定 \(N\)，第二项只须 \(i\le N\)，其 \(j\) 尾项受几何级数控制。外区 \(v\ge1/2\) 只有普通角幂。这样提取的就是 \(z^\nu\) 那一支。应在泛 \(\nu\) 下分支，最终才取 \(\nu=0\) 的 Taylor 系数。

没有根式的部分在固定阶只产生有限个 \(x\) 的 Laurent 单项。对每一项，在 2 处分开的两个延拓积分相加为零，因此它们不出现在 (40.3) 中。这个操作允许把 \(x=0\) 原本相消的各项分别延拓。它不要求拆开后存在一个共同的绝对收敛带。

外层换元在端点也有控制。令 \(K_0=1-Ah\)，则 \(K_0\ge t\)，\(K/K_0=1-zt/K_0\) 在小复圆盘内一致远离零，\(W\) 有界，\(r=O(h)\)。第 7 节内区的 \(x\simeq1\) 峰在积分后至多给 \(1/h\)，由 (40.3) 的外权吸收。中区的上限和下限估计同第 7 节。对分开后的每一个系数，下一节还将给出直接可积的界。因此取 \(z\) 系数时没有来自 \(t,h\) 边界的新项。

## 2　消去 \(x,h,t\) 三个积分

记 \(H_s(h)={}_2F_1(s,1-s;1;1-h)\)。对整数 \(a\)，
\[
 \mathscr M_\nu(x^a/d_x)=(-1)^a H_{\nu+a}(h),\qquad
 \mathscr M_\nu(x^a/d_x^3)=\frac{(-1)^a}{2}\partial_h H_{\nu+a-1}(h).
 \tag{40.4}
\]
第一式先在 \(0<\Re s<1,\ s=\nu+a\) 内证明。把 \(d_x^{-1}\) 按 \(4(1-h)x/(1+x)^2\) 展开，各项积出 \(\mathrm B(s+i,1-s+i)\)，合并成 \(\Gamma(s)\Gamma(1-s)H_s(h)\)。第二式用 \(\partial_h d_x^{-1}=-2x d_x^{-3}\)。两式均按同一半轴积分延拓。

为完整指定算法，从 \(B_\delta\) 取一个单项
\[
          c\,t^i A^l h^b r^u U^v x^\omega R^e,\qquad \delta=1,3 .
\]
这里的 \(b\) 是 \(h\) 的整数指数。在 \(R^{e-1-\nu}\) 中取 \((\rho x)^j\) 项，令 \(m_0=3+u-j\)。再从 \((1-z)^{m_0-1},D^{-1-\nu-v-j},K^{-m_0}\) 中分别取第 \(a_0,a_1,a_2\) 阶，要求 \(v+j+a_0+a_1+a_2=N\)。令
\[
\begin{gathered}
 P=3+i+u+v+a_1+a_2,\qquad Q=l+v+j,\quad H=1+b+u,\\
 m=m_0+a_2,\qquad a=\omega+j,\\
 c_*=
 c\,(-1)^a\binom{e-1-\nu}{j}
 (-1)^{a_0}\binom{m_0-1}{a_0}
 \frac{(1+\nu+v+j)_{a_1}}{a_1!}\frac{(m_0)_{a_2}}{a_2!}.
\end{gathered} \tag{40.5}
\]
本小节的 \(m\) 只标记 \(K_0\) 的分母幂。外层剩下 \(t^{P+\nu}A^{Q+2\nu}h^{H+\nu}K_0^{-m}\)。其中 \(P\ge m,\ H\ge1\)，在 \(\delta=3\) 时 \(H\ge2\)。固定 \(N\) 后 \(s\) 的取值位于有限个紧集。\(H_s\) 级数第 \(i\ge1\) 个系数为 \(O(1/i)\)，由 Gamma 比值的一致渐近式可见，故 \(H_s=O(1+|\log h|)\)，\(\partial_h H_s=O(1/h)\)。结合 \(K_0\ge t\) 即得小 \(|\nu|\) 下的可积上界。

展开 \(K_0^{-m}=\sum_{\ell\ge0}b_\ell(Ah)^\ell\)，其中 \(b_\ell=(m)_\ell/\ell!\)。\(m>0\) 时系数非负，绝对收敛可用上段的界，\(m\le0\) 时为有限和。令
\[
 T_\ell=\mathrm B(P+1+\nu,\ell+Q+1+2\nu),\quad
 I(\gamma,s)=\frac{\Gamma(\gamma)^2}
            {\Gamma(\gamma+s)\Gamma(\gamma+1-s)}.
\]
按 \(1-h\) 展开并用 Gauss 求和，\(\int_0^1h^{\gamma-1}H_s(h)\,dh=I(\gamma,s)\) 对 \(\Re\gamma>0\) 成立。对导数积分分部时，\(H_s(1)=1\)，零端由上述估计消失。于是 (40.3) 中每个单项在总因子 \(\frac32 e^{-5\nu/3}\) 内的贡献为
\[
\begin{array}{ll}
 \delta=1:&
 c_*\displaystyle\sum_{\ell\ge0} b_\ell T_\ell
                  I(\ell+H+1+\nu,\nu+a),\\[3pt]
 \delta=3:&
 \displaystyle\frac{c_*}{2}\left\{\mathrm B(P-m+1+\nu,Q+1+2\nu)
 -\sum_{\ell\ge0} b_\ell T_\ell(\ell+H+\nu)
                  I(\ell+H+\nu,\nu+a-1)\right\}.
\end{array} \tag{40.6}
\]
首个 Beta 项正是 \(h=1\) 的边界项。个别低 \(\ell\) 项若有非正整数 Gamma 参数，应按 \(1/\Gamma\) 的整函数值解释。

## 3　固定阶只需要有限个多重 \(\zeta\) 值

对第二行的和，先在外面保留 \(\ell+H+\nu\)，再把 \(H,a\) 同时减一。两行的 \(T_\ell I\) 遂有同一分解
\[
\begin{split}
 U_\ell(\nu)&=\frac{\Gamma(1+\nu)\Gamma(\ell+1+\nu)^2}
                      {\Gamma(\ell+1)\Gamma(\ell+1+3\nu)},\\
 T_\ell I&=U_\ell(\nu)
 \frac{(1+\nu)_P(\ell+1+2\nu)_Q(\ell+1+\nu)_H^2}
 {(\ell+1+3\nu)_{P+Q+1}(\ell+1+2\nu)_{H+a}(\ell+1)_{H+1-a}} .
\end{split} \tag{40.7}
\]
负下标按 \((x)_{-r}=1/(x-r)_r\) 解释。\(m>0\) 时 \(b_\ell=(\ell+1)_{m-1}/(m-1)!\)。提出 \(U_\ell\) 后，连同此多项式和可能的额外线性因子，余下的有理函数在无穷至多为 \(O(\ell^{-2})\)。其 \(\nu\) 导数满足同一界。\(U_\ell=O(\ell^{-\Re\nu})\)，故在原点邻域能逐项取系数。

写 \(\mathsf H_\ell(w_1,\ldots,w_s)=\sum_{\ell\ge i_1>\cdots>i_s\ge1}\prod i_j^{-w_j}\)，空字取 1。由
\[
 U_\ell=\frac{\Gamma(1+\nu)^3}{\Gamma(1+3\nu)}
             \prod_{i=1}^\ell \frac{(1+\nu/i)^2}{1+3\nu/i}
\]
可知乘积的第 \(r\) 阶系数是总权 \(r\) 的有限调和和。具体地，将 \(r\) 写成所有有序正整数分拆 \(w\)，各字的系数为 \(\prod a_{w_i}\)，其中 \(a_1=-1,\ a_j=4(-3)^{j-2}\) 对 \(j\ge2\) 成立。前面的 Gamma 比值按 \(\log\Gamma(1+x)\) 展开，一次项相消。式 (40.6) 的单独 Beta 项及有限和也只需 Gamma 比值和有理函数。

把有理部分的 Taylor 系数按 \(\ell\) 作部分分式。所有极点在 \(-d,\ d\ge1\) 为整数。设
\[
 S_w(d,p)=\sum_{\ell\ge0}\frac{\mathsf H_\ell(w)}{(\ell+d)^p}.
\]
当 \(p=1\) 时，统一取截断并减去 \(S_w(1,1)\) 的同一截断和。由于有理部分在无穷至少二次衰减，每个字的简单极点系数相加为零。故可将 \(S_w(1,1)\) 记为零。\(p>1\) 时 \(S_w(1,p)=\zeta(p,w)\)。对于 \(d>1\)，换一次求和下标给出
\[
\begin{split}
 S_\varnothing(d,p)-S_\varnothing(d-1,p)&=-(d-1)^{-p},\\
 S_{(a,w)}(d,p)-S_{(a,w)}(d-1,p)
 &=-\sum_{\ell\ge0}\frac{\mathsf H_\ell(w)}
                       {(\ell+1)^a(\ell+d)^p}.
\end{split} \tag{40.8}
\]
移位产生的截断尾项至多是对数幂除以截断长度，趋于零。第二行再分式化，字长已经减一，有限步后结束。权四以内用迭代积分对偶、级数乘法与积分洗牌，分别有 \(\zeta(2,1)=\zeta_3,\ \zeta(2,1,1)=\zeta_4,\ \zeta(2,2)=3\zeta_4/4,\ \zeta(3,1)=\zeta_4/4\)。例如后两式可比较 \(\zeta_2^2=2\zeta(2,2)+\zeta_4=2\zeta(2,2)+4\zeta(3,1)\)。更高权允许直接保留收敛的多重 \(\zeta\) 值。

## 4　最高权为何只乘一个四次多项式

固定一个 \(d\ge1\)，把 (40.7) 在 \(\ell=-d,\nu=0\) 附近的因子分成在该点为零与不为零的两组。前一组都是 \(\ell+d+c\nu\)。净分母次数至多为 2。事实上，若 \(d\le H\)，分子 \((\ell+1+\nu)_H^2\) 足以抵去三组分母中的两组。若 \(d>H\)，整数 \(H+a,H+1-a\) 中至多有一个不小于 \(d\)。

再看不带 \(\nu\) 的分母。式 (40.2) 每项的 \(h,x\) 幂满足 \(b\le\omega\)。由 (40.5)
\[
               H+1-a=2+b+u-\omega-j\le m-1 .
\]
在第二行变换 \(H,a\) 后左边不变。因此 \((\ell+1)_{H+1-a}\) 中的正长度因子总被 \(b_\ell\) 抵去。若有净二重极点，其全部奇异因子必为
\[
                 \frac1{(\ell+d+2\nu)(\ell+d+3\nu)} .
\]
净次数不超过 1 的项在第 \(r\) 阶只产生至多 \(1+r\) 重极点。由 (40.8) 得到的权也至多 \(1+r\)，因为乘积中的调和和只占用剩下的 Taylor 阶数。净二重项在最高权上只需把正则因子取为 \(\ell=-d,\nu=0\) 的常数。减去这个常数后的每项至少含一重 \(\ell+d\) 或 \(\nu\)，使权界下降一。式 (40.8) 的差也降低至少一权，故在最高权上 \(d\) 可一律换成 1。

因此最高权共同乘
\[
 \sum_{\ell\ge0}\frac{U_\ell(\nu)}
                   {(\ell+1+2\nu)(\ell+1+3\nu)}
       =\mathcal V(\nu).
\]
其第零项为 \(\zeta_2\)。前因子是有理数，可以从第零阶的 \(\zeta_2\) 系数确定。由第 7 节式 (14)、(15)，\([z^n]C_{\rm PS}(0,z)\) 的这个系数正是 \(g_n/d\)。这里只用到 \(\zeta_2\) 的无理性来区分它和有理余项。指数 \(e^{-5\nu/3}\) 的正阶也只贡献较低权。

## 5　加回次级对及低阶结果

第 7 节式 (8)、(9) 的 SS 角变量记为 \(h_s\)，令 \(s=z(1-h_s^2),\ R_s=\sqrt{1-s},\ K_s=2/(1+R_s)\)。在
\[
 \sum_{j=2}^6 \mathcal P_j \frac{K_s^{j+2\nu}}{j+2\nu}
\]
中用 \(R_s\) 代替式 (8) 的 \(R\)，并用 \(\Lambda=\lambda-2\log K_s\)。记 \([s^N h_s^{2l}]\) 系数为 \(B_l(\nu)+\lambda A_l(\nu)\)，其中 \(l=0,1\)。令
\[
 W_l(\nu)=\frac{4^{-\nu}}2\,\mathrm B(l+1/2,N+2+\nu)
  =\frac{1}{2^{l+1}}
       \frac{\Gamma(1+\nu)^2}{\Gamma(1+2\nu)}
       \frac{(1+\nu)_{N+1}}{(1/2+\nu)_{N+l+2}} .
\]
于是
\[
 [z^n](E_s,D_s)=
 \frac{e^{-5\nu/3}\sin\pi\nu}{8\pi\nu}
     \sum_{l=0}^1(B_l W_l-A_l W_l',-A_l W_l).
\]
这里 \(W_l'\) 来自 \(\lambda=\log4-\log(1-h_s^2)-L\)。两项中 \(D_s\) 和 \(\nu E_s\) 的第 \(q\) 阶系数权都至多为 \(q\)。最后将 \(C=C_{\rm PS}+\nu E_s\) 代入第 7 节式 (13)
\[
 F_{m,j;n}=d^m\binom mj q!\,[z^n\nu^q]
              (C_{\rm PS}+\nu E_s+jD_s).
\]
这也完成了 (40.1) 的证明。

直接计算得到四阶单对数
\[
\begin{aligned}
 F_{3,1;-1}&=\frac{177899}{10125}+\frac{34\pi^2}{135},\\
 F_{3,1;0}&=\frac{9054921616}{52093125}-\frac{134548\pi^2}{14175}
                   +\frac{832}{3}\zeta_3-\frac{536\pi^4}{135},\\
 F_{3,1;1}&=-\frac{8063632772171}{1875352500}+\frac{5256694\pi^2}{42525}
                   -2560\zeta_3+\frac{8576\pi^4}{135}.
\end{aligned} \tag{40.9}
\]
按顺序约为 \(20.0559497504,\ 26.7605764093,\ 30.9645319088\)。

**独立核对领先幂。** 暂用第 7.9 节的 \(\alpha_s/(4\pi)\)、\(n_f\) 及喷注函数约定，记 \(q_{ij},g_{ij}\) 为剥去相应最高味数颜色后，第 \(i\) 阶累积喷注在 \(L=0\) 处的第 \(j\) 阶导数。按 [Dixon、Moult、Zhu 的两圈初值 (25)、(26)](https://arxiv.org/pdf/1905.01310#page=5)，
\[
 q_{20}=\frac95\zeta_2+\frac{703847}{24000},\quad
 g_{20}=-\frac8{15}\zeta_2+\frac{2344}{1125},\quad
 g_{21}=-\frac{68}{75},\quad g_{22}=\frac4{15}.
\]
后两项来自第 7.9 节的低阶演化。将[时间样矩 (A6)–(A8)](https://arxiv.org/pdf/1905.01310#page=13) 和[对数矩 (A11) 及其下方二阶矩](https://arxiv.org/pdf/1905.01310#page=14)代入该文式 (10)。记 \(\mathcal L(a,b,c)=-7a/6+49b/36-331c/216\)，后两个系数含 \(2\log y\) 的 Taylor 因子。得到
\[
\begin{gathered}
 g_{31}=2g_{20}-172/1125,\quad g_{32}=2g_{21},\qquad g_{33}=2g_{22},\\
 q_{31}=\tfrac43 q_{20}+\mathcal L(g_{20},g_{21},g_{22})
          -105799/162000,\qquad
 q_{42}=2q_{31}+\mathcal L(g_{31},g_{32},g_{33}).
\end{gathered}
\]
用[硬矩 (A14)](https://arxiv.org/pdf/1905.01310#page=15)，转回本文规范给
\[
             \frac{q_{42}}4-\frac{71}{96}g_{32}
                 +\left(\frac{31}{16}-\frac7{12}\zeta_2\right)g_{33},
\]
与 (40.9) 第一行相同。这个核对只适用于 \(n=-1\)。

执行 `python -B src/mixed_moments.py` 可重建[三行结果](../results/mixed_moments.json)。[程序](../src/mixed_moments.py)中 `row(n,k)` 返回指定 \(z^n\) 上到 \(a^k\) 的全部正对数列。高于权四时，符号 `Z_p_q_...` 保留严格降序定义的收敛多重 \(\zeta\) 值。程序不读取任何低阶系数文件，只在完成积分后对照第 7 节的 12 个已知数，并独立比较领先幂的共线演化。
