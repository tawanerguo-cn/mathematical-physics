# 28b　原图上一条非单态夸克流的首项

[第 26 节](26_double_soft.md)的原图允许以下带方向的夸克圈
\[
                  L-N-H-P-J-R-G-V-S-X-Z-F-L .
\]
本文计算这条流在双软共线缩放下的**首个齐次积分**。给胶子用费曼规范，给矢量流用完整横向投影。两种切口的分子均从 \(z^3\) 开始。\(S\) 在右侧时，这一项经过软动量、硬能量和角度积分后，在维数的亚纯延拓下非零。它与 \(S\) 在左侧时的实积分有不同的相位。按第 26 节的标量截距，相应的候选幂为 \(z^{2+11b_{\rm dim}}\)。

这里保留一对有向标记和一条有向费米圈。把这个齐次积分识别为原角矩的留数，还需要从角矩到物理区域的匹配论证。即使这一步成立，同一物理斜率上仍可能有其他图、其他标记或共轭项。下文不对它们的和作非零判断。

## 1　颜色和动量

胶子边为 \(NS,HQ,GX,VW,PW,QZ,FW,QJ\)，三胶顶点只有 \(Q,W\)。固定 \(\operatorname{tr}(T^iT^j)=\delta^{ij}/2\)，以边名代替该边的伴随色指标，记 \([e_1,\ldots,e_n]=\operatorname{tr}(T^{e_1}\cdots T^{e_n})\)。完整收缩给
\[
\begin{split}
 &[NS,HQ,PW,QJ,GX,VW,NS,GX,QZ,FW]\\
 &\quad{}\times f^{HQ,QJ,QZ} f^{VW,FW,PW}
       =-\frac{N_c^3-1/N_c}{64}.
\end{split} \tag{28b.1}
\]
这一步尚未除以 Born 色数，也未乘费米圈负号。把每个 \(f^{ijk}\) 写为
\(-2i\,\operatorname{tr}([T^i,T^j]T^k)\)，再用
\(\sum_i T^i_{rs}T^i_{uv}=(\delta_{rv}\delta_{su}-\delta_{rs}\delta_{uv}/N_c)/2\)，共 \(4\cdot 2^8\) 项。对 \(SU(3)\) 得 \(-5/12\)。

动量按第 26.1 节取向。为区分硬动量 \(b\) 和维数参数，本节写 \(w=b_{\rm dim}\)，\(D=4+2w,\ h=1+w\)。总动量 \(q\) 取 \(q^2=2\) 的单位。令 \(c\) 为 \(j+\mathsf k\) 的光状首项，\(d=a+b\)，于是 \(q=c+d\) 在首层成立。以下标量均为普通内积
\[
 A=a\cdot c,\qquad B=b\cdot c,\qquad C=a\cdot b,\qquad
 \rho=A+B,\qquad A+B+C=1,\qquad E=c^0=\rho/\sqrt2 .
\]
取 \(j\to t c,\ \mathsf k\to(1-t)c,\ 0<t<1\)，写
\((j+\mathsf k)^2=zs\)，\(p_i=z r_i c+O(z^{3/2})\)，其中 \(r_i>0\)。从现在起 \(x,y\) 表示提掉一重 \(z\) 的软动量。\(S\) 在右时，\(x+y\) 在壳上，\(x\) 是虚动量。所有首层公式先取有限软动量和硬相空间内点。

## 2　为何要保留共线虚度

记 \(J_*=j+\mathsf k\)。在 \(Q\) 点按 \((HQ,QJ,QZ)\) 的次序，去掉软动量后的顶点为
\[
 V_{\sigma\lambda\nu}=-2\mathsf k_\nu g_{\sigma\lambda}
       +\mathsf k_\sigma g_{\lambda\nu}+\mathsf k_\lambda g_{\nu\sigma}.
\]
用 \(j^2=\mathsf k^2=0\) 得到矩阵恒等式
\[
\begin{split}
 \not J_* \gamma^\sigma\not j\gamma^\lambda \not J_*
      V_{\sigma\lambda\nu}
 &=2J_*^2\{(D-2)\mathsf k_\nu\not{\mathsf k}
      +j_\nu\not J_*+J_{*\nu}\not j-(J_*\cdot j)\gamma_\nu\}\\
 &=2zs\,[(D-2)(1-t)^2+2t]c_\nu\not c+O(z^{3/2}).
\end{split} \tag{28b.2}
\]
例如 \(\not J_* \not j\not J_*=J_*^2\not{\mathsf k}\)。直接把 \(j,\mathsf k\) 都替换成同向向量会丢掉这一阶。

\(P\) 点的 \(\not j\gamma^\mu\not j\) 给 \(2j^\mu\not j\)。要核对丢去的 \(p_1,p_2\) 项，只需在含一次软修正的项中令所有其余共线向量都正比于 \(c\)。此时 \(p_i\) 的首项仍沿 \(c\)，整个收缩为零，因为 \(\not c\gamma^\sigma\not c=2c^\sigma\not c\) 且 \(c^2=0\)。这也适用于 \(NH\) 和 \(Q\) 顶点的修正。式 (28b.2) 以外的两条软费米线各给一重 \(z\)，故剩余链只须取零阶。\(N,P,Z\) 点分别给 \(2c,2tc,2b\)，\(W\) 点的完整张量收缩留下
\[
 U_{\alpha\beta}=-2A g_{\alpha\beta}+a_\alpha c_\beta+c_\alpha a_\beta.
\]
后两项保留了内部胶子的纵向分量。

令 \(\Pi_{\mu\nu}=-g_{\mu\nu}+q_\mu q_\nu/q^2\)。硬迹的一段可以直接化为
\[
 \not d\gamma^\mu\not c\gamma^\nu\not d\,\Pi_{\mu\nu}=\not u,\qquad
 u=M(a+b)-N c,\quad M=2(D-2)\rho,\quad N=2C(D-3+\rho).
\]
本节 \(M,N\) 是标量。剥去共同符号、耦合及颜色后，首层分子是
\[
\begin{split}
 &z^3\,16t s B[(D-2)(1-t)^2+2t]\,64C\,P_D(x,y),\\
 &64C P_D(x,y)=
 U_{\alpha\beta}\operatorname{tr}[
 \not u\gamma^\chi\not a\gamma^\alpha
 \not x\not c\not y\gamma_\chi\not b\gamma^\beta].
\end{split} \tag{28b.3}
\]
沿圈逆向通过某些边时，动量的负号作为统一符号提出。取 \(\operatorname{tr}{\bf1}=4\)。把迹循环移到 \(\gamma_\chi\not b\gamma^\beta\not u\gamma^\chi\)，该段等于
\(-2\not u\gamma^\beta\not b-(D-4)\not b\gamma^\beta\not u\)。于是 \(P_D(c,y)=P_D(x,c)=0\)，在四维有
\[
\begin{split}
 P_4(x,y)={}&A\{(uy)(cx)-(uc)(xy)+(ux)(cy)\}\\
 &-\frac{cx}{2}\{A(uy)-(uc)(ay)+(ua)(cy)\}.
\end{split} \tag{28b.4}
\]
括号内并列字母表示内积。下文还用 \(P_g=P_D^{\mu\nu}g_{\mu\nu}\)。在四维，\(P_g=-2A(uc)\)。[检查程序](../src/fermion_flow.py)保留了 \(D\) 的符号值，并检验 \(N\) 代入后 \(P_g\) 以及 \(P_D\) 在两条硬腿上的四个取值都是多项式。

## 3　右侧虚圈和固定长度的检验

提掉各自的 \(z\) 幂以后，\(LN,GV,GX\) 的首项依次为
\[
 s+2c\cdot(x+y),\qquad 2Ar_1+2a\cdot x,\qquad 2Br_2+2b\cdot y .
\]
给这三条线的正长度依次命名为 \(T,\ell,m\)。依[第 6 节的 RRR 核](06_cuts.md)，记
\[
 X=T c+\ell a,\quad Y=T c+m b,\quad Z=-(X-Y)^2,\quad
 W=\alpha X+\beta Y,\qquad \beta=1-\alpha.
\]
除去相位和共同常数，\(S\) 在右侧时的核为
\[
 \Gamma(w)\Gamma(h)\int_0^1
 \frac{P_D(\partial_X,\partial_Y)}{4}
        \left[ Z^{-w}(W^2)^{-h}\right]d\alpha .
 \tag{28b.5}
\]
两个导数对独立向量作用，再代入上述 \(X,Y\)。这由 \(\exp[-2X\cdot x-2Y\cdot y]\) 的高斯源得到。用 \(Z=2C\ell m\) 提前替换会漏掉度规项。

固定正长度时只须让两个导数都落在 \(W^2\) 因子上，就能读出 \(1/w\) 系数。它的被积函数为
\[
 \frac{\alpha\beta}{(W^2)^3}\{2P_4(W,W)+A(uc)W^2\}.
\]
令 \(h_a=\alpha\ell,\ h_b=\beta m,\ \delta=Ah_a+Bh_b\)。大括号等于
\[
 2A\{MC(Ah_a^2+Ah_a h_b+2Bh_b^2)
          +M\rho T\delta-N\delta^2\}.
\]
由 \(M=4\rho,\ N=2C(1+\rho)<4C,\ \delta^2\le\rho(Ah_a^2+Bh_b^2)\)，该式严格为正。要把这个结果推广到全长积分，必须另查长度端点。下面的计算也说明固定长度的正性为何不能直接用于已延拓的积分。

## 4　软能量与长度的亚纯积分

每条实测腿的相空间和能量权给 \(r_i^{2h}dr_i\)。分母 \(HP,VW\) 各给一个 \(1/r_1\)，\(HQ,XZ\) 各给一个 \(1/r_2\)。其中 \(VW,XZ\) 的首层分别为 \(2Ar_1,2Br_2\)。保留这两条线的全部因子，第一臂有
\[
 \frac{1}{2A}\int_0^\infty dr_1\,r_1^{2w}e^{-2A\ell r_1}
     =\Gamma(1+2w)(2A)^{-2-2w}\ell^{-1-2w}.
\]
第二臂同理。两者乘上 \(d\ell\,dm\) 得
\[
 \Gamma(1+2w)^2 (4AB)^{-2-2w}
           \ell^{-2w}m^{-2w}\,d\log\ell\,d\log m .
\]
先取 \(T=1\)。用 \(\mathcal R=2AB/C\)，置
\[
 \ell=\frac{B\,u_1}{\alpha C},\qquad
 m=\frac{A\,u_2}{\beta C},\qquad
 Z=\frac{\mathcal R u_1u_2}{\alpha\beta},\qquad
 W^2=\mathcal R(u_1+u_2+u_1u_2).
\]
将 (28b.5) 的 \(\Gamma(w)\Gamma(h)\) 留在外面。对两个长度及 \(\alpha\) 积分后，再提出
\(\mathcal R^{-2-2w}(AB/C^2)^{-2w}\)，余量记为 \(\mathcal I(w;A,B,C)\)。

为说明如何取其极点，记 \(D_*=X-Y\)。两次微分除以原核后的乘子为
\[
\begin{split}
 &-w(w+1)\frac{P_D(D_*,D_*)}{Z^2}
   -\frac{wP_g}{2Z}
   +wh\frac{\alpha P_D(W,D_*)-\beta P_D(D_*,W)}{ZW^2}\\
 &\hspace{12mm}+\alpha\beta\left\{
       h(h+1)\frac{P_D(W,W)}{(W^2)^2}
        -\frac{hP_g}{2W^2}\right\}.
\end{split} \tag{28b.6}
\]
设附加分母是 \((W^2)^k Z^l\)，分子含 \(u_1^i u_2^j\)。用对数测度，令
\(p=1+w+k,\ a_1=i-l-3w,\ a_2=j-l-3w\)。两次 Euler 积分给
\[
 \int \frac{u_1^{a_1}u_2^{a_2}}{(u_1+u_2+u_1u_2)^p}
        d\log u_1\,d\log u_2
 =\frac{\Gamma(p-a_1)\Gamma(p-a_2)\Gamma(a_1+a_2-p)}{\Gamma(p)} .
 \tag{28b.7}
\]
可先对独立幂在三个分子 Gamma 参数实部为正的域内积分，再按右端继续。剩余 \(\alpha,\beta\) 的权是 \((\alpha\beta)^{3w}\) 乘非负整数幂。式 (28b.6) 的五类 \((k,l,i+j)\) 依次为
\((0,2,2),(0,1,0),(1,1,2),(2,0,2),(1,0,0)\)。
因此 \(p-a_1,p-a_2\) 在 \(w=0\) 都是正整数。令 \(n=1+k+2l-i-j\)，只余 \(\Gamma(-n-7w)\) 有极点，(28b.7) 的留数为
\[
 \frac{(-1)^{n+1}(k+l-i)!(k+l-j)!}{7\,n!\,k!}.
\]
前三类有显式 \(w\)，不贡献 \(\mathcal I\) 的 \(1/w\)。余下两类用 (28b.4) 和 \(\int_0^1\alpha\beta\,d\alpha=1/6\) 即得
\[
 \boxed{\displaystyle
 \mathcal I=\frac{A^2(MC-2NB)}{28Cw}+O(1)
            =\frac{A^2(A-\rho B)}{7w}+O(1) .}
 \tag{28b.8}
\]
长度积分后这个留数可以变号。

## 5　硬端点和共线卷积

此处补齐硬相空间及剩余分母。横向角度用 \(2\sqrt z\) 为单位，\(j,\mathsf k\) 的两个横坐标为 \((1-t)L,-tL\)，实测腿为 \(v_1,v_2\)，\(|v_1-v_2|^2=1\)。于是
\[
\begin{split}
 s&=4 E^2 t(1-t)|L|^2,\\
 (p_1+j)^2/z^2&\longrightarrow 4 E^2t r_1|v_1-(1-t)L|^2,\\
 (p_2+\mathsf k)^2/z^2&\longrightarrow 4 E^2(1-t)r_2|v_2+tL|^2 .
\end{split}
\]
恢复 \(T\) 时，令 \(\ell,m\) 同乘 \(T\)。(28b.5) 有两个向量导数，核的齐次次数为 \(-4h\)，两长度权另给 \(-4w\)。故 \(T\) 积分给 \(\Gamma(-3-8w)s^{3+8w}\)。\(NH,RJ\) 的分母各为 \(s\)，分子 (28b.3) 含 \(s\)，净幂为 \(s^{2+8w}\)。

两实测腿的测度和能量权给 \(E^{4h+2}\)，\(j,\mathsf k\) 的二体劈裂 \(s^w ds[t(1-t)]^w dt\) 给 \(E^{2h}[t(1-t)]^{1+2w}\)。再计 \(HP,HQ\) 和净 \(s\) 幂，得到 \(E^{8+22w}\) 及
\[
  \int_0^1 t[t(1-t)]^{2+10w}\big[(D-2)(1-t)^2+2t\big]dt .
\]
该积分在四维为 \(11/420\)。固定实测相对角的单位向量 \(e\)，平移横坐标后，横向双卷积按两次无质量二点积分给
\[
 \int \frac{d^{2h}U\,d^{2h}V}
 {U^2 V^2[(U+V-e)^2]^a}
 =\pi^{2h}\frac{\Gamma(h-1)^2\Gamma(h-a)\Gamma(a+2-2h)}
                  {\Gamma(a)\Gamma(3h-a-2)},\qquad a=-2-8w .
\]
这里同样先以独立幂定义亚纯积分。该比值在泛 \(w\) 下非零。

剩下的硬三体测度为 \((ABC)^w\,dA\,dB\)。分子给 \(64 C B\)，\(LF,RG\) 给 \((2C)^{-2}\)。结合第 4 小节提出的幂和 \(E=\rho/\sqrt2\)，把只依赖维数及能标的公共因子留在外面，定义
\[
 \mathcal H(w)=
  \int_{A,B>0,\ A+B<1}
  dA\,dB\;\rho^{8+22w}
 A^{-4-5w} B^{-3-5w} C^{1+7w}\mathcal I(w;A,B,C).
\]
可以先去掉分子和两个软导数，核的 \(\mathcal R\) 幂随之增加 1，净 \(s\) 幂变为 \(-1+8w\)。这样得到的标量权为
\(\rho^{2+22w}(AB)^{-3-5w}C^{-1+7w}dA\,dB\)，换成 \(\rho,r=A/\rho\) 后与[式 (27.5)](27_scalar.md)的能量与反冲角权相同。

对含分子的 \(\mathcal H\)，取 \(A=\rho r,\ B=\rho(1-r)\)。由 (28b.8)，在 \(1/(7w)\) 外面，\(r\) 积分是
\[
 \mathrm B(-5w,-2-5w)-\rho\,\mathrm B(-1-5w,-1-5w)
       =\frac{4\rho-2}{5w}+O(1).
\]
对 (28b.6) 中的其余项，四个双线性取值和 \(P_g\) 在代入 \(N=2C(D-3+\rho)\) 后都是多项式。提取 \(\mathcal I\) 之前约定的公共幂后，双线性取值至多再乘 \((B/C)^i(A/C)^j/\mathcal R,\ i+j=2\)，度规项没有这一因子。它在 \(C=0\) 至多损失一重 \(C\)，在固定 \(r\) 的 \(\rho=0\) 处是零次。总测度在这两个端点都有严格余量。\(r=0,1\) 分开，各自至多给简单极点，所以 \(\mathcal I\) 的 \(O(1)\) 项不能改变下面的双极点
\[
 \boxed{\displaystyle
 [w^{-2}]\mathcal H(w)
       = \frac{1}{35}\int_0^1 \rho^5(1-\rho)(4\rho-2)\,d\rho
       =\frac1{1470}.}
 \tag{28b.9}
\]
此有理数只对应所定义的 \(\mathcal H\)。色因子、虚圈相位、\(\Gamma(w)\Gamma(h)\)、\(T\) 积分、共线卷积及其它公共归一化还在外面。

## 6　结论范围与复核

按第 6 节的切割约定，\(S\) 在左、右分别对应 LRR、RRR。提出相同的整体相位后，前者的齐次积分对一般实维数为实数，后者多出 \(-e^{i\pi w}\)。分子中的两个软动量在两项中有相同的有向定义，均按 (28b.5) 的源导数生成。由 (28b.9)，右侧实系数并非恒零，故这两个有向齐次项的和在泛 \(w\) 下非零。这一相位判据不适用于再加上反向收缩后只取实部的和。

上述 Euler 积分的计算采用各自独立幂的亚纯延拓。它给出指定齐次项的检验，未证明对物理传播子幂先让所有重合的角矩极点合并，再取留数时仍只需这一对项。即使单个有向图出现该分支，也不能直接推断完整谱中某一列对数超出上界。

运行 `python -B src/fermion_flow.py` 可重建[检查记录](../results/fermion_flow.json)。程序逐项做色收缩，另用一组精确四维 Dirac 矩阵检查共线链的零、一次和二次 \(\sqrt z\) 系数。后者是样例核对，一般动量的化简见 (28b.2)。其余检查覆盖符号 \(D\) 的五个张量投影、固定长度的恒等式、(28b.7) 的全部移位和两个端点积分。
