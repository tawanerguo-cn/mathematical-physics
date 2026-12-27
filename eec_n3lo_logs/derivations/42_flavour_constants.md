# 42　最高味数谱的常数列与普通角幂分支

[第 40 节](40_mixed_moments.md)给出了每个正对数列。这里求出还缺的普通角幂分支 \(H\)，从而把同一计算延伸到 \(L^0\)。仍取 [第 7 节](07_highest_flavour.md) 的四维开角谱、Born 归一化、\(a=\alpha_s(Q)/(2\pi)\)、\(f=T_F n_f\)、\(d=2/3\)、\(L=\log z\)。记
\[
 F_{m,j;n}=[a^{m+1} C_F f^m z^n L^j]\,
           \frac1{\sigma_0}\frac{d\Sigma}{dz},\qquad
 H_n(\nu)=[z^n]H(\nu,z).
\]
由第 7 节式 (2)、(12)，在 \(m\ge0,\ n\ge-1\) 时
\[
 \boxed{\displaystyle
 F_{m,0;n}=d^m m!\,[\nu^m]\left\{ H_n(\nu)
             +[z^n](C_{\rm PS}+\nu E_s)\right\}.} \tag{42.1}
\]
这里 \(H=\mathcal Q_{\rm PP}+H_{\rm PS}\)。取常数列时，\(z^\nu=e^{\nu L}\) 贡献其常数 1，显含 \(L\) 的 \(\nu L D_s\) 不贡献。式 (42.1) 中的 \(C_{\rm PS}\) 和 \(E_s\) 已在第 40 节完全确定。

**普通角幂分支只需一个共同函数。** 有 \(H_{-1}=0\)。对每个 \(n\ge0\) 存在原点正则的有理函数 \(\mathcal A_n,\mathcal B_n\in\mathbb Q(\nu)\)，使得
\[
 \begin{split}
 H_n(\nu)&=e^{-5\nu/3}\frac{\sin\pi\nu}{\pi\nu}
             \left(\mathcal A_n(\nu)+\mathcal B_n(\nu)\mathcal W(\nu)\right),\\
 \mathcal W(\nu)&=-2\int_0^1\frac{x^\nu\log x}{1+x}\,dx
            =2\sum_{l=0}^\infty\frac{(-1)^l}{(l+1+\nu)^2},\\
 [\nu^r]\mathcal W&=2(-1)^r(r+1)(1-2^{-r-1})\zeta_{r+2}.
 \end{split} \tag{42.2}
\]
下文给出 \(\mathcal A_n,\mathcal B_n\) 的有限算法。它们直接由衰变张量决定，不需要在任一扰动阶匹配未知的常数。

## 1　如何从原积分分出普通角幂

沿用第 7 节式 (5) 的 \(t,r,\lambda\)，记
\[
 A=1-t,\quad D=1-zt,\quad K=1-Ar-zt,\quad
 U=\frac{ztA}{D},\quad W=\frac{t+Ar-zt}{D}.
\]
先提出 (42.2) 的指数和正弦因子，余下要算的是 \(\nu\mathcal I\) 的普通角幂部分。两个初级探测器的积分全部属于这一支。代入第 7 节式 (3) 得
\[
 \nu\mathcal I_{\rm PP}
 =\nu\int_0^1\!\!\int_0^1 t^3 A^\nu r^3(1-r)^{\nu-1}
 \left\{\frac{(1-z)A}{2D^4}
       +\frac{(1-z)A^3}{2D^2K^2}
       +\frac{zA^2[1+A(1-r)]}{D^3 K}\right\}dt\,dr . \tag{42.3}
\]
因 \(1-Ar\ge t\)，可以直接按 \(z\) 展开 \(K^{-1}\)。

对混合探测器令
\[
 v=\frac{\lambda}{1-\lambda},\quad \rho=\frac UW,\quad
 p=\frac{\rho}{v},\quad h=\frac rW,\quad d_p^2=(1-p)^2+4hp.
\]
将 \(\sqrt\Delta=W\lambda d_p\) 代入第 7 节式 (5)，得
\[
 \begin{split}
 \nu\mathcal I_{\rm PS}={}&\frac32\int_0^1\!\!\int_0^1
       \frac{t^2 A^{1+\nu}r^{1+\nu}}{D^3}\,dt\,dr
       \ \nu\int_0^1\lambda^{\nu-1}
       \left(B_0+\frac{B_1}{d_p}+\frac{(1+p) B_3}{d_p^3}\right)d\lambda,\\
 B_0={}&2[U(1-\lambda)+W\lambda]-4-4rU-4Ar\lambda-r\lambda
                              -r(2-\lambda)^2/\lambda,\\
 W\lambda B_1={}&2(1+t^2)+2Atr(2-\lambda)+A^2r^2(2-\lambda)^2
              +(4+2t)Ar\lambda+3A^2r^2\lambda^2\\
        &+4r^2U(U+A\lambda)+4rU(2-\lambda)/\lambda,\\
 W^2\lambda^2 B_3={}&-r(2A^2\lambda+4AU+4U^2/\lambda).
 \end{split} \tag{42.4}
\]
括号中的核等于 \((4/3)A G_\phi\)。这一形式保留了完整方位平均。

**取普通角幂的规则。** 固定 \(0<\lambda<1\) 先取 \(z^n\) 系数，再将各项的 \(\lambda\) 积分从充分大的 \(\Re\nu\) 亚纯延拓到零附近。这个规则只给 \(H_{\rm PS}\)。若先令 \(\nu=0\)，两支角幂重合，规则便不能用来分支。

为证明它，像第 7 节式 (6) 那样分割 \(v\) 轴。内区 \(0<v<2\rho\) 只有 \(z^\nu\) 乘整次幂，外区 \(v\ge1/2\) 可直接展开。在中区 \(2\rho<v<1/2\)，写
\[
 (1+v)^{-1-\nu}AWvG_\phi=\sum_{i,j\ge0} c_{ij}v^i p^j .
\]
提出 \(1/(AW)\) 后，每项积分为
\[
 c_{ij}\rho^j
 \frac{(1/2)^{\nu+i-j-1}-(2\rho)^{\nu+i-j-1}}{\nu+i-j-1}.
\]
下限项含 \(\rho^{\nu+i-1}\)，全部归入第 40 节处理的 \(z^\nu\) 分支。上限项正好是把同一个固定 \(v\) 展开项从 0 积到 \(1/2\) 的延拓值。固定 \(n\) 后，上限项只需 \(j\le n\)。关于 \(i\) 的尾项由第 7 节给出的半径 \(0.65\) 的一致全纯界控制，在充分大的 \(\Re\nu\) 下可逐项积到 0。外区加上这一延拓就是固定 \(\lambda\) 展开后的全区间积分。这个论证在一般的非整数 \(\nu\) 下识别两支，随后各自延拓。下节还将直接检验每个展开项在 \(t,r\) 端点的可积性。

由 \(W_0=t+Ar\ge\max(t,r)\)，\(W/W_0\) 在小圆盘内一致远离零，且 \(U=O(z)\)。固定 \(\lambda\) 展开的 \(p\) 从一阶开始，(42.3)、(42.4) 都没有负角幂。这就给出 \(H_{-1}=0\)。

## 2　化到两类双积分

记 \(b_l(M)=(M)_l/l!\)，即 \([x^l](1-x)^{-M}\)，容许 \(M\) 为非正整数。对 (42.3) 中的每一项写成 \(c z^v(1-z)^b A^Q(1-r)^R D^{-p}K^{-M_0}\)。在 \((1-z)^b,K^{-M_0},D^{-p}\) 中依次取第 \(i,s,l\) 项，要求 \(i+s+l=n-v\)。取
\[
 P=3+s+l,\quad M=M_0+s,\qquad
 c_*=c(-1)^i\binom bi b_s(M_0)b_l(p).
\]
该项贡献 \(c_* J_{\rm PP}\)，其中
\[
 J_{\rm PP}=\nu\int_0^1\!\!\int_0^1
        \frac{t^P A^{Q+\nu} r^3(1-r)^{R+\nu-1}}{(1-Ar)^M}\,dt\,dr .
 \tag{42.5}
\]
这里 \(P\ge M+1,\ R=0,1\)。当 \(\Re\nu>0\) 时，\(1-Ar\ge t\) 即给出可积界。

对 (42.4) 记 \(c_{ji}=(-1)^i\binom ji\binom{j+i}i\)，下标出界取零。由
\[
 d_p^{-1}=(1-p)^{-1}\left(1+\frac{4hp}{(1-p)^2}\right)^{-1/2},
 \qquad \partial_h d_p^{-1}=-2p d_p^{-3}
\]
可知，\(1,d_p^{-1},(1+p)d_p^{-3}\) 的 \(p^j h^i\) 系数分别为
\[
 c_{ji}^{(0)}=\delta_{j0}\delta_{i0},\qquad
 c_{ji}^{(1)}=c_{ji},\qquad
 c_{ji}^{(3)}=-\frac{i+1}{2}(c_{j+1,i+1}+c_{j,i+1}).
\]
从 \(B_\delta\) 取一项 \(c\,t^\alpha A^\beta r^\gamma U^u W^e\lambda^\omega\)，分母中的 \(W,\lambda\) 计入指数。乘上 \(p^j h^i\) 后，\(\lambda\) 积分给出
\[
 \nu\,\mathrm B(\nu+\omega-j,j+1)=\frac{\nu j!}{(\nu+\omega-j)_{j+1}} .
\]
分母至多有一个零因子，故该比值在原点正则。令 \(M_0=j+i-e,\ p_0=3+u+j-M_0\)。从 \((W_0-zt)^{-M_0}\) 和 \(D^{-p_0}\) 取第 \(s,l\) 项，要求 \(s+l=n-u-j\)。写
\[
 \begin{gathered}
 P=2+n+\alpha,\qquad Q=1+\beta+u+j,\qquad
 H'=1+\gamma+i,\qquad M=M_0+s,\\
 c_*=\frac{3c}{2}c_{ji}^{(\delta)}
       b_s(M_0)b_l(p_0)\frac{\nu j!}{(\nu+\omega-j)_{j+1}} .
 \end{gathered}
\]
该项贡献 \(c_* J_{\rm PS}\)，其中
\[
 J_{\rm PS}=\int_0^1\!\!\int_0^1
       \frac{t^P A^{Q+\nu} r^{H'+\nu}}{[1-A(1-r)]^M}\,dt\,dr .
 \tag{42.6}
\]
这次的分母是 \(W_0=t+Ar\)，唯一需同时检查的角点是 \(t=r=0\)。有
\[
 P+H'-M=3+\alpha+\gamma+u+e+l\ge2 ,
\]
因为 \(e\ge-2\)，在 \(e=-2\) 时还必有 \(\gamma\ge1\)。于是各项在 \(|\Re\nu|<1/4\) 下绝对可积。连同第 7 节对两支的一致估计，这保证固定 \(\lambda\) 展开没有漏掉外层端点项。

## 3　两类积分为什么只给出一个共同函数

将 (42.5)、(42.6) 的两个分母分别按 \(Ar\)、\(A(1-r)\) 展开。\(M>0\) 时，非负展开系数和上节的可积界允许在 \(\Re\nu>0\) 逐项积分，\(M\le0\) 时只有有限项。定义
\[
 U_\ell=\frac{\Gamma(1+\nu)\Gamma(\ell+1)}{\Gamma(\ell+1+\nu)}
     =\prod_{i=1}^\ell(1+\nu/i)^{-1}.
\]
此处的 \(U_\ell\) 专用于普通角幂。两个 Beta 积分给出
\[
 \begin{split}
 J_{\rm PP}&=\sum_{\ell\ge0} b_\ell(M) U_\ell
 \frac{P!(\nu)_R(\ell+1)_3}
      {(\ell+Q+1+\nu)_{P+1}(\ell+1+\nu)_{3+R}},\\
 J_{\rm PS}&=\sum_{\ell\ge0} b_\ell(M) U_\ell
 \frac{P!(1+\nu)_{H'}}
      {(\ell+Q+1+\nu)_{P+1}(\ell+1+\nu)_{H'+1}} .
 \end{split} \tag{42.7}
\]
例如 PP 的第二个积分是 \(\nu\,\mathrm B(\ell+4,\nu+R)\)，所以 \((\nu)_R\) 已含端点减除的效果。有限和全为有理函数。

当 \(M>0\) 时，\(b_\ell(M)=(\ell+1)_{M-1}/(M-1)!\)。提出 \(U_\ell\)，按 \(y=\ell+\nu\) 对剩下的有理函数作部分分式。两个分母各由互异的 \(y+b\) 组成，\(b\ge1\) 为整数。因此至多有二重极点，系数为 \(\nu\) 的多项式。分母与分子次数之差在 PP、PS 中分别是 \(P+R+2-M\) 和 \(P+H'+3-M\)，都至少为 2。于是简单极点系数之和为零，且由 \(U_\ell=O(\ell^{-\Re\nu})\) 得原和在零附近局部一致收敛。

先取 \(\Re\nu>0\)，记
\[
 S_p(b)=\sum_{\ell\ge0}\frac{U_\ell}{(\ell+b+\nu)^p},\qquad
 T_b=S_1(b)-1/\nu,\qquad V_b=S_2(b).
\]
由 \(U_{\ell-1}-U_\ell=\nu U_\ell/\ell\) 和 \(U_{\ell+1}/(\ell+1)=U_\ell/(\ell+1+\nu)\)，有 \(S_1(1)=1/\nu\)。共同的 \(1/\nu\) 乘上简单极点系数之和恰为零。用同一差分关系将 \(S_p(b+1)\) 换成
\[
 S_p(b)-(b+\nu)^{-p}
    +\nu\sum_{\ell\ge1}\frac{U_\ell}{\ell(\ell+b+\nu)^p}.
\]
最后一项再分式化，令 \(c=b+\nu\)，得到
\[
 \begin{split}
 T_1&=0,\qquad T_{b+1}=\frac b c T_b-\frac b{c^2},\\
 V_1&=\mathcal W(\nu),\qquad
 V_{b+1}=\frac b c V_b-\frac{\nu}{c^2}T_b+\frac{\nu-b}{c^3}.
 \end{split} \tag{42.8}
\]
为算初值，用 \(U_\ell/(\ell+1+\nu)=\mathrm B(\ell+1,1+\nu)\)，再把另一个分母写为幂积分。求等比和后换元 \(x=y(1-t)\)，
\[
 V_1=\int_0^1\!\!\int_0^1\frac{[y(1-t)]^\nu}{1-ty}\,dt\,dy
   =\int_0^1 x^\nu dx\int_x^1\frac{dy}{y(1+x-y)}
   =-2\int_0^1\frac{x^\nu\log x}{1+x}\,dx .
\]
这证明了 (42.2) 的全部公式。实际求值时，对每个简单极点用 \(T_b\)，对每个二重极点用 \(V_b\)，将结果分为有理部分和 \(\mathcal W\) 的系数，最后按上节的 \(c_*\) 求和即可。所有移位递推都在原点正则。

## 4　最高权抵消与四阶结果

用第 40 节的 \(\mathcal Z_{\le w},\mathcal V\)，以及
\[
 g_n=[z^n](-8+128z-528z^2+800z^3-400z^4).
\]
第 40 节第 4 小节给出 \([z^n]C_{\rm PS}(0,z)\) 中 \(\zeta_2\) 的系数为 \(g_n/d\)。三体树的各角幂系数都是有理数，且 \(\mathcal W(0)=\zeta_2\)，故由 (42.1) 及 \(\zeta_2\) 的无理性，
\[
                        \mathcal B_n(0)=-g_n/d .
\]
在第 \(m\) 阶，(42.2) 中的有理部分乘正弦因子至多给出权 \(m\)。乘 \(\mathcal W\) 的项若用到 \(e^{-5\nu/3}\mathcal B_n(\nu)\) 的正阶，则权至多为 \(m+1\)。余下项与第 40 节的 \(C_{\rm PS}\) 合并，而 \(\nu E_s\) 至多贡献权 \(m\)。因此
\[
 \boxed{\displaystyle
 \frac{F_{m,0;n}}{d^m m!}
 -\frac{g_n}{d}[\nu^m]\left(\mathcal V(\nu)
             -\frac{\sin\pi\nu}{\pi\nu}\mathcal W(\nu)\right)
       \ \in\ \mathcal Z_{\le m+1}.} \tag{42.9}
\]
括号中的函数从 \(-3\zeta_3\nu+14\zeta_4\nu^2\) 开始。常数列的权上界为 \(m+2\)，在 \(n=-1\) 或 \(n\ge5\) 时降为 \(m+1\)。这是对显式表达式的陈述，无须假定不同权的常数线性独立。

四阶常数列的前三个角幂为
\[
 \begin{split}
 F_{3,0;-1}&=-\frac{25401451}{607500}-\frac{254}{15}\zeta_3
                            +\frac{5467}{4050}\pi^2,\\
 F_{3,0;0}&=\frac{2604224157971}{9724050000}
 -\frac{171517}{2976750}\pi^2-\frac{19412}{189}\zeta_3
 -\frac{436}{45}\pi^4-\frac{224}{9}\pi^2\zeta_3+992\zeta_5,\\
 F_{3,0;1}&=\frac{584222545015997}{147684009375}
 -\frac{6535124837}{26790750}\pi^2+\frac{256168}{189}\zeta_3
 +\frac{7048}{81}\pi^4+\frac{3584}{9}\pi^2\zeta_3-15872\zeta_5 .
 \end{split} \tag{42.10}
\]
数值依次约为 \(-48.8451708209,-66.6490005336,-80.2511637170\)。为化简权五的结果，使用
\(\zeta(4,1)=2\zeta_5-\zeta_2\zeta_3\)，
\(\zeta(3,2)=3\zeta_2\zeta_3-11\zeta_5/2\)，
\(\zeta(2,3)=9\zeta_5/2-2\zeta_2\zeta_3\)，其余用迭代积分对偶。三式可由深度二和公式、\(\zeta_2\zeta_3\) 的级数乘法与积分洗牌
\(\zeta_2\zeta_3=6\zeta(4,1)+3\zeta(3,2)+\zeta(2,3)\) 联立得到。

## 5　复算与独立核对

[计算脚本](../src/flavour_constants.py)的 `ordinary(n,q)` 返回 \(\mathcal A_n,\mathcal B_n,H_n\) 到 \(\nu^q\) 的 Taylor 系数。`constants(n,k)` 将其与第 40 节的计算合并，返回 \(a^1,\ldots,a^k\) 的常数列。高于权五时允许保留收敛多重 \(\zeta\) 值，例如 `Z_5_2` 表示 \(\zeta(5,2)\)。从项目目录运行 `python -B src/flavour_constants.py` 可复算[结果与对照记录](../results/flavour_constants.json)。

对 \(n=-1,0,1,2,3\)，三个阶次各做五项精确比较。树级用第 7 节的三体公式。NLO 用 [Dixon 等的 \(B_{N_f}\) 式 (15a)](https://arxiv.org/pdf/1801.03219#page=8)，由 \(d\cos\chi\) 转为 \(dz\) 乘 2。为说明取常数的方式，令 \(M=-\log(1-z),\ V=\operatorname{Li}_2(z)+M^2/2\)。[该文式 (10) 的基函数](https://arxiv.org/pdf/1801.03219#page=3)保留 \(L^0\) 后，式 (15a) 用到的项为
\[
 \begin{split}
 (g_1^{(1)},g_2^{(1)})&\longmapsto(-M,0),\\
 (g_1^{(2)},g_2^{(2)},g_3^{(2)},g_4^{(2)})&\longmapsto
 \left(2(V+\zeta_2),\ \zeta_2-2\operatorname{Li}_2(z),\
  4\sum_{j\ge0}\frac{z^{j+1/2}}{(2j+1)^2},\ \zeta_2\right),\\
 g_1^{(3)}&\longmapsto
 -6\left(\operatorname{Li}_3\!\left(\frac{-z}{1-z}\right)-\zeta_3\right)
                      -2M(V+\zeta_2).
 \end{split}
\]
NNLO 对照项目归档的 [v20ffcol 表](../evidence/v20ffcol.json)，先校验归档文件摘要再读取常数列。上述 15 项的差均精确为零。三个对照输入只在核验函数中使用。式 (42.10) 由本节和第 40 节的公式直接算出，未用独立四阶谱核对。所有结论均限于第 7 节指定的非单态最高味数颜色结构和开角普通函数。
