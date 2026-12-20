# 局部反冲下完整四体软匹配项的权五 GPL

这里把 [单态总式](v20sing.md) 的 \(\mathcal G_P\) 全部积分到闭式。包括同线的两对和异线的四对，保留对 \(z\) 的完整依赖。输入只用四体树干涉、局部反冲的积分软因子和一圈振幅中与树成比例的有限项。这个分块依赖反冲方案。用此结果替换单态求值器的 Gsame 和 Gcross 两列后，还需保留 \(\mathcal F,\mathcal B,\mathcal R_P\) 与两个三体贡献。

全角结果由下列两张有理表和式 (12) 的有限矩阵和给出。权最大的 GPL 是五。任一开角只需求有限个代数根、对数及 GPL，常数由物理端点分支指定。

|代表|有理表|非零系数|状态数|微分连接数|
|---|---|---:|---:|---:|
|同线|[v20sing_g.json.gz](../results/v20sing_g.json.gz)|674|730|3433|
|异线|[v20sing_cross_g.json.gz](../results/v20sing_cross_g.json.gz)|1960|2286|11757|

[直接求值器](../src/v20sing_gsolve.py) 用局部级数算这些 GPL。[有理 Hermite 约化器](../src/v20sing_hermite.py) 另外生成标准单极形式。下面的定义沿用 \(dz\) 密度、Born 归一、\(a_s=\alpha_s/(2\pi)\)，提出了 \(a_s^3\kappa\)。本页的变量 \(a\) 用于角度有理化。

## 1　两个测量轨道

探测腿记为 1、2，未测腿为 3、4。设
\[
 X=\frac{1-k}{1-zk},\quad Y=k,\quad q=zXY,\quad
 x=tX,\quad y=tY,\quad g=zxy,\quad A=x-g,\quad B=y-g,\quad
 m=1-x-y+g=(1-t)(1-tq),
\]
\[
 Z=\frac{gm}{AB},\qquad J=\frac{t(1-q)}{1-zk}\,\frac{(xy)^2}2 ,
 \qquad 0<t,k<1 .
\]
这是 [四体树](v20four_uv.md) 的能量图。这里的 \(m\) 就是 [单态总式](v20sing.md) 的 \(P\)。反冲静系的六个成对质量为
\[
 (g,Au,A(1-u),Bv,B(1-v),m),\qquad
 v=u+Z-2uZ+2\sqrt{u(1-u)Z(1-Z)}\cos\phi.
\]
方向平均是 \(du\,d\phi/(2\pi)\)。记 \(\ell_A=\log(A/m),\ell_B=\log(B/m),\lambda=1-Z\)，以及
\[
 C=\ell_A\ell_B+(\ell_A+\ell_B)\log Z-\operatorname{Li}_2(1-Z).
\]
以 [树迹公式](../src/singlet_born.py) 中的 \(G_s\) 按两种味顺序取值
\[
 K_s=G_s(g,Au,A(1-u),Bv,B(1-v),m),\qquad
 K_c=G_s(Au,g,A(1-u),Bv,m,B(1-v)).
\]
各 \(q\bar q\) 线内交换两腿时 \(G_s\) 反号，交换两整条线时不变。应用这些置换及 \(x,y\) 交换，得到
\[
\begin{split}
 G_{\rm same}&=\int dk\,dt\,du\,\frac J2\langle K_s\rangle_\phi
 \left[\ell_A\log u-\operatorname{Li}_2(1-u)\right],\\
 G_{\rm cross}&=\int dk\,dt\,du\,\frac J4\langle K_c\rangle_\phi
 \left[C-2\ell_A\log(1-u)+2\operatorname{Li}_2(u)\right],\\
 \mathcal G_P&=G_{\rm same}+G_{\rm cross}.
\end{split}\tag{1}
\]
例如，同线时四个带符号的跨线偶极相等。对 \(13\) 偶极，\(\log^2(Au)-\log^2u-2\log m\log(Au)\) 中与 \(u\) 无关的常数乘奇函数，球平均为零。系数为 \(2\times4\times2/32\)。异线时 \(\log(g/m)=\ell_A+\ell_B+\log Z\)，两个其余的混合偶极经同时交换探测腿和未测腿后相等，得到第二行。这一步只对能量与角度均已积分的投影成立。

## 2　消去两个方向变量

置 \(H=g+Au+Bv,\ \bar H=x+y-H,\ v_0=u+Z-2uZ\)。角平均的第一条根为
\[
 R(u)=\sqrt{(g+Au+Bv_0)^2-4B^2u(1-u)Z(1-Z)} .
\]
两种平均分母 \(1/H,1/\bar H\) 分别给 \(1/R(u),1/R(1-u)\)。易验
\[
 R(0)=g+BZ=ta,\quad R(1)=t(1+q-a),\quad
 a=\frac{zk(1-y)}{1-zy},\qquad q<a<1.
\]
\(R^2\) 的二次项系数是 \(t^2(1-q)^2\)。因此取
\[
 D=q+(1-q)r,\qquad
 u=\frac{r[a+(1-a)r]}D,\qquad
 1-u=\frac{(1-r)[q+(1-a)r]}D,\qquad
 \boxed{\frac{du}{R(u)}=\frac{dr}{tD}}.
 \tag{2}
\]
全段 \(0\le r\le1\) 上根均取正。这个参数化同时把 \(u\) 和 \(1-u\) 拆成一次因子。

**同线。** 提出分母 \(g m(A+m)(B+m)\)，把剩余的 \(H\) 部分记作 \(N_s/H\)。若 \(N(a,b,c,d,e,f)\) 是 singlet_born.numerator，则
\[
 N_s=(B+m)N(g,Au,A(1-u),Bv,B(1-v),m)
 -(A+m)N(g,Bv,B(1-v),Au,A(1-u),m).
\]
另一半是同时以 \(1-u,1-v\) 替换 \(u,v\) 并取负。以 \(v\) 为变量对 \(N_s\) 除以 \(H\)，商关于 \(v\) 至多一次，所以只需代 \(v=v_0\)。余式是 \(u\) 的三次式。把反向项的 \(u\) 也换回正向，括号中的测量核变成
\[
 \ell_A\log\frac{u}{1-u}+\operatorname{Li}_2(u)-\operatorname{Li}_2(1-u).
\]
普通多项式部分的 \(u^j\) 矩依次为
\[
 \frac{H_j}{j+1},\qquad
 \frac{H_{j+1}^{(2)}-H_{j+1}/(j+1)}{j+1}.
\]
根式部分用式 (2)。有理因子成为 \(D^{-4},\ldots,D^2\) 的组合。所需角 GPL 字母为
\[
 0,\quad 1,\quad-\frac q{1-q},\quad-\frac a{1-a},\quad-\frac q{1-a}.
 \tag{3}
\]
[同线程序](../src/v20sing_g.py) 用这些字母生成 [54 个角函数系数](../results/v20sing_angular.json.gz)。

**异线。** 写 \(U=Au,\ V=Bv,\ (a_0,b_0,c_0,d_0,e_0,f_0)=(U,g,A-U,V,m,B-V)\)。按 \(G_s\) 四个有符号项的顺序，把对应的分子记为 \(N_i\)。则
\[
 K_c=\frac{N_1(1-x)(1-y)-N_2(1-y)\bar H-N_3(1-x)H+N_4H\bar H}
 {U(B-V)H\bar H(1-x)(1-y)} .
 \tag{4}
\]
相对于 \(V\) 作多项式除法和部分分式。除 \(H,\bar H\) 外，出现一条光样分母
\[
 \left\langle\frac1{B-V}\right\rangle_\phi
 =\frac1{B|u-\lambda|}.
\]
式 (4) 分子在 \(V=B\) 处能被 \(B(U-A)+gm=AB(u-\lambda)\) 整除。[异线程序](../src/v20sing_cross.py) 直接在有理多项式环验了余式为零。故在 \(u=\lambda\) 附近留下有限跃变，
\[
 \langle K_c\rangle_\phi
 =Q(u)+S(u)\operatorname{sgn}(u-\lambda)
 +\frac{T(u)}{R(u)}+\frac{\bar T(u)}{R(1-u)}.
 \tag{5}
\]
\(Q\) 的多项式部分为常数，另有简单极点 0。\(S\) 的多项式部分也是常数，极点为 \(0,x/A,-y/A\)。\(T,\bar T\) 的多项式部分至多一次，极点分别为 \(0,-y/A\) 及 \(0,x/A\)。系数由式 (4) 的除法唯一指定。变号项按 \(Q+S\)、\(-2S\,\mathbf1_{0<u<\lambda}\) 两段处理，在第二段换 \(u=\lambda r\)。后两项用式 (2) 和 \(u\mapsto1-u\) 后的式 (2)。

在 \(T/R\) 中，原极点 \(u=-y/A\) 的两个原像都是有理数域 \(\mathbb Q(t,k,z)\) 中的元素。同样结论适用于 \(\bar T/R\) 的 \(u=x/A\)。置 \(G=1-zk-ztk(1-k)\)，两组原像为
\[
 \left(\frac{k}{k-1},\frac{zk(k-1)}G\right),
 \qquad
 \left(\frac{zk}{zk-1},\frac{ztk(k-1)}G\right).
 \tag{6}
\]
这是异线也能沿用同一个有理能量图的关键。所有角字母除 (3)、(6) 外只需 \(x/A,-y/A,1/\lambda,x/(A\lambda),-y/(A\lambda)\)。

式 (5) 的四项单独含 \(u=0\) 极点。先统一取 \(u>\delta\)。映射后各项在相应端点的 \(u\) 分别为该端点距离乘 \(1,\lambda,a/q,1+q-a\) 加二阶项。若某项的 \(u^{-1}\) 留数为 \(c_i\)，则 \(\sum c_i=0\)。各自取正则化常数后还须加
\[
 C\sum_i c_i \log \xi_i,\qquad
 (\xi_1,\xi_2,\xi_3,\xi_4)=(1,\lambda,a/q,1+q-a).
 \tag{7}
\]
留数相消已用有理恒等式核对。这里 \(C\) 是式 (1) 异线测量核在原点的值。[252 项角函数结果](../results/v20sing_cross_angular.json.gz) 已含式 (7)。

## 3　高度数极点、尺度积分与边界

令 \(G(a,w;r)'=G(w;r)/(r-a)\)，\(G(;r)=1\)，端点用 \(\log r,\log(1-r)\) 的常数项。对数按一次因子拆开，二对数按
\(d\operatorname{Li}_2(f)=-\log(1-f)d\log f\) 积分，初值为 0 或 \(\zeta_2\)。角平均与下一层的尺度平均都只须计算
\[
 \operatorname{FP}\int_0^1 (r-p)^{-j}G(w;r)\,dr,\qquad
 \operatorname{FP}\int_0^1 r^j G(w;r)\,dr.
\]
简单极点给 \(G(p,w;1)\)，其余用有理原函数分部积分，余项有一个更短的单词。程序核验了两端没有需要额外 Taylor 边界的高阶极点。数值上若局部坐标取 \((1-r)/(1-r_*)\)，须在正则化时把局部对数替换为 \(-\log(1-r_*)\)。在异线初次试算中漏了这项，独立球面积分即显示偏差。现在按原变量取常数。

同线的尺度坐标取 \(s=t\)，异线取 \(s=1-t\)。对角结果中的 \(G(w;1)\) 使用
\[
 dG(a_1,\ldots,a_d;1)=
 \sum_i G(a_1,\ldots,\widehat a_i,\ldots,a_d;1)
   d\log\frac{a_{i-1}-a_i}{a_{i+1}-a_i},
 \qquad a_0=1,\quad a_{d+1}=0 .
 \tag{8}
\]
恒等相同的邻字母按共同移动极限合并。以上字母的差和有理前因子在 \(s\) 中均分解成一次因子，生成器逐项检查。于是递归地把所有角函数写成 \(s=0\) 常数乘尺度 GPL。尺度平均再按上面的分部积分完成。两个轨道分别选取了适合其端点行为的基点。

* 同线在 \(t=0\) 有 \(a=zk,\ \operatorname{FP}\ell_A=\log X,\ \log(a/q)=-\log X\)。[715 项原函数投影](../results/v20sing_t.json.gz) 还未把 \(\log(a/q)\) 与 \(-\log X\) 合并。
* 异线在 \(t=1\) 有 \(a=q,\ \operatorname{FP}\ell_A=\log[(X-q)/(1-q)]\)，\(\ell_B\) 交换 \(X,Y\)。\(\operatorname{FP}\log Z=\log[z(1-q)/(1-z)]\)，\(\operatorname{Li}_2(\lambda)\to\zeta_2\)。\(\log(a/q),\log(1+q-a),\log\lambda\) 均趋零。唯一需要注意的移动首字母是 \(1/\lambda\) 趋向 1。它只在单字母时出现，先替成 \(G(1/\lambda;1)=\log Z\)。[异线尺度程序](../src/v20sing_crossk.py) 给出 [1960 项投影](../results/v20sing_cross_t.json.gz)。

四体的绝对可积性允许式 (1) 中的置换和角平均。式 (7) 先在固定内部能量点对齐下端点，才把投影交给下一层。两个方向的尺度原函数都用同一取向的 \(s\in(0,1)\)。

## 4　最后一层的有限 GPL 表达式

两张有理表都有 states、matrix、weights 和 vletters。状态 \(\Phi_i(k)=(L,c,w,v)\) 表示
\[
 \prod_{\ell\in L}\log \ell\ \zeta_2^c\
 G(w;1)G(v;1).
\]
同线的 \(L\) 存为 \(\log X\) 的幂次。角单词 \(w\) 存 vletters 的零基下标，尺度单词 \(v\) 存随 \(k,z\) 变化的有理字母。非空状态权数为 \(|L|+2c+|w|+|v|\)，最多四。weights 的每个非零项为 \([i,p,d]\)，表示 \(R_i=p/d\)。多项式的每项按 \([[\nu_t,\nu_k,\nu_z,\nu_b],c]\) 存储，\(\nu_t=\nu_b=0\)。matrix 的第 \(i\) 行每个 \([j,p,c]\) 表示 \(d\Phi_i\) 中的 \(c\Phi_j\,d\log p\)，均由乘积法则和式 (8) 生成。于是
\[
 d\Phi=\sum_p A_p\Phi\,d\log p,\qquad
 G_{\rm orbit}=\int_0^1 R\Phi\,dk .
\]
按 powers 里的幂次组成公分母 \(M\)。其中的因子次数最多二次。剩余与 \(k\) 无关的分母因子仅 \(z,1-z\)。先代入指定的 \(z\)，再取
\[
 L=\gcd(M,M'),\qquad D=M/L,\qquad
 B=D L'/L,\qquad H=\sum_p A_p Dp'/p,\qquad N=MR .
 \tag{9}
\]
此处 \(L\) 在本节后文只指多项式。\(D\) 无重根。即使原表的字母在指定角度合并，\(B,H\) 仍是多项式。特别地 \(z=1/2\) 时 \(2k^2z^2-k^2z-2kz+1=1-k\) 与端点重合，不能假定列出的各因子互素。

设 \(h=\deg D,\ l=\deg L,\ m_*=\max(h+l,\deg N)\)。依权数从大到小解
\[
 N=DP'-BP+PH+LS,\qquad
 \deg P\le m_*-h+1,\qquad[k^l]P=0,\qquad\deg S<h.
 \tag{10}
\]
因 \(A_p\) 严格降权，处理一个状态时 \(PH\) 已由高权状态确定。解法只须一个 \(m_*+1\) 阶有理逆矩阵。前面各列是 \(D(k^j)'-Bk^j\) 的系数，\(0\le j\le m_*-h+1,\ j\ne l\)，其余列是 \(Lk^j,\ 0\le j<h\)。齐次式要求有理函数导数 \((P/L)'=-S/D\) 只有简单极点且无多项式部分。导数不能有非零的简单极点留数，故 \(S=0\) 且 \(P/L\) 为常数，固定第 \(l\) 次系数后只剩零解。中心角的同线与异线矩阵维数分别为 36 和 32，[精确回代](../results/v20sing_hermite.json) 另覆盖 \(37/100\)。[同线](../results/v20sing_g_hermite.json.gz)与[异线](../results/v20sing_cross_g_hermite.json.gz)各自保存了 \(1/2\) 的非零 \(P,S\)。

令 \(k_*\) 是开区间内任意无极点的基点。按根 \(D(a)=0\) 取
\[
 T_a=\frac1{D'(a)}\begin{pmatrix}H(a)&0\\ S(a)&0\end{pmatrix},\qquad
 U(k)=\left[I+\sum_{d=1}^5
 \sum_{a_1,\ldots,a_d}
 G(a_1-k_*,\ldots,a_d-k_*;k-k_*)\ T_{a_1}\cdots T_{a_d}
 \right]\binom{\Phi(k_*)}{0}.
 \tag{11}
\]
只有最左因子能用到 \(S\)，且其余每个非零因子均降一权，故式 (11) 的和在五权后严格终止。对每个测量轨道，答案为
\[
 \boxed{G_{\rm orbit}(z)=
 \left[\operatorname{FP}_{k=e}\ (P(k)/L(k),\,1)\ U(k)\right]_{e=0}^{e=1}.}
 \tag{12}
\]
求导得 \(R\Phi\)，故积分常数在两端相减时抵消。若 \(L\) 在 \(e\) 处有 \(l_e\) 阶零，只须 \(U\) 在该端到 \(l_e\) 阶、不带对数的 Taylor 系数。设 \(\tau=k\) 或 \(1-k\)，\(\tau\,dU/d\tau=T(\tau)U\)。由式 (11) 的端点正则化常数 \(U_{0,0}\) 得
\[
 U_{0,p}=T_0^pU_{0,0}/p!,\qquad
 U_{n,p}=(nI-T_0)^{-1}
 \left(\sum_{j=1}^n T_j U_{n-j,p}-(p+1)U_{n,p+1}\right),
\]
对 \(n\ge1\) 降序取 \(p=5,\ldots,0\)。这明确给出全部端点数据。开区间内的表观极点沿同侧绕过。能量图中每个实际角字母在全段以外或固定在端点，\(k\) 内部的字母碰撞保持原函数连续，合并的四体项无内点奇性。上、下侧延拓得到相同实值。极近端点时，程序用机器浮点选择局部展开中心，须另留保护位并复核路径。

## 5　核验与复算

[局部级数程序](../src/v20sing_gsolve.py) 直接沿式 (9) 之前的三角微分系统和 \(R\Phi\) 计算原函数。对复路径各段以 Taylor 递推，对两端用 \(\tau^n\log^p\tau\) 递推。合并后的所有负幂应消失，文件中保留它们的数值残数。输出的 acb 半径只包含有限截断时的运算误差。表中小数按不同阶和检验精度缩写。


| \(z\) | \(G_{\rm same}\) | \(G_{\rm cross}\) | \(\mathcal G_P\) | 其余部分用无调节样本的 \(S\) |
|---:|---:|---:|---:|---:|
|0.37|−0.013675124367012|−0.018273793999422|−0.031948918366434|−0.073781 ± 0.000518|
|0.50|−0.015802138419487|−0.023086701021952|−0.038888839441439|−0.100941 ± 0.000416|

中心角的同线 [72 阶上侧](../results/v20sing_g_1_2_72_1.json) 与 [88 阶下侧](../results/v20sing_g_1_2_88_-1.json) 相差 \(4.15\times10^{-23}\)。异线 [44 阶上侧](../results/v20sing_g_cross_1_2_44_1.json) 与 [68 阶下侧](../results/v20sing_g_cross_1_2_68_-1.json) 相差 \(7.08\times10^{-13}\)。后一文件的最大残余负幂系数为 \(1.65\times10^{-20}\)。在 \(z=0.37\)，[同线](../results/v20sing_g_37_100_76_1.json) 取 76 阶，与[下侧 56 阶](../results/v20sing_g_37_100_56_-1.json) 相差 \(6.81\times10^{-17}\)。[异线](../results/v20sing_g_cross_37_100_52_1.json) 取 52 阶，残余虚部均在 \(8\times10^{-16}\) 以内。它们是诊断量，不能视为最后一位的严格认证。极低截断不可靠，试算中曾在 20 阶见到约 \(10^{-4}\) 的虚部。

* [同线角检查](../results/v20sing_gcheck.json)与[异线角检查](../results/v20sing_crosscheck.json) 在三组 \((t,k,z)\) 上对照角 GPL 和另一条直接极角积分，最大差分别小于 \(2.4\times10^{-37}\)、\(5.4\times10^{-16}\)。后者最差在 \(t=0.93\)，检查用有限阶 Gauss 规则。异线另用 [原始树的方位积分](../tests/v20sing_phi.py) 在跃变两边逐点核对式 (5) 以及式 (6) 的变量变换。
* [连接检查](../results/v20sing_gconn.json) 在 \(k=2/5,z=1/2\) 以 \(10^{-11}\) 的步长作对称差分，同线 730 维、异线 2286 维的最大导数偏差都低于 \(2\times10^{-20}\)。
* [另一条三维计算](../src/v20sing_gdirect.py) 直接在 \(v_0\) 上的原始树值中补回方位平均的差，保留 \(u,t,k\) 作实积分。它共享 Born 输入和角平均恒等式，没有使用 \(r\) 变量、GPL、Hermite 约化或插值。两角的 [92 阶结果](../results/v20sing_gdirect.json) 与四个 GPL 值的绝对差都小于 \(1.5\times10^{-8}\)。旧的四维直接核在 [v20sing_quad.json](../results/v20sing_quad.json) 中也保留了两个测量轨道。
* 三次切割的组合见 [v20sing_gsummary.json](../results/v20sing_gsummary.json)。只把无调节样本中的 \(\mathcal G_P\) 替成式 (12)，不加回已在 \(\mathcal B\) 内取过的 \(gg\) 项。统计标准误只估计其余四体和五体部分。

### 复算

直接用两张有理表时，按下面的求值命令运行即可。最后六个整数参数依次给出角度的分子、分母、局部级数截断阶、十进制工作精度、延拓侧，以及同线 0 或异线 1。程序不依赖其他角度的结果。接口 stripped_GP("0.37", n=64, dps=82) 返回两轨道和，接近端点时需单独提高截断阶和精度。

~~~powershell
$env:PYTHONPATH="$PWD\build\lib;$PWD\src"
$env:OPENBLAS_NUM_THREADS=1
$env:PYTHONUTF8=1
python src/v20sing_gsolve.py 1 2 72 85 1 0
python src/v20sing_gsolve.py 1 2 88 92 -1 0
python src/v20sing_gsolve.py 1 2 44 68 1 1
python src/v20sing_gsolve.py 1 2 68 82 -1 1
python src/v20sing_gsolve.py 37 100 56 78 -1 0
python src/v20sing_gsolve.py 37 100 76 84 1 0
python src/v20sing_gsolve.py 37 100 52 75 1 1
~~~

从树迹重新生成两张表和独立检查用下列命令。最后一项还读取 [单态数值估计](v20sing.md) 已保存的逐组结果。

~~~powershell
python src/v20sing_g.py
python src/v20sing_gk.py
python src/v20sing_cross.py
python src/v20sing_crossk.py
python src/v20sing_hermite.py
python tests/v20sing_phi.py
python tests/v20sing_gcheck.py
python tests/v20sing_crosscheck.py
python src/v20sing_gdirect.py
python tests/v20sing_gsummary.py
~~~


