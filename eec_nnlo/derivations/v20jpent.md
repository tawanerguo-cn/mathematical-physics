# N=(0,1,3,7,15) 的两个单圈五边形

按 [单圈正向区域](v20rvjet.md) 中的 \(A_{3,\rm RV}(b)\)，\(b=-\epsilon\)。颜色 \(C_F C_A T_F n_f\) 下两个外掩码 \((6,7),(6,14)\) 的 [分项与总和](../results/v20jpent.json) 为
\[
\begin{aligned}
 A_{3,\rm RV}\big|_{\text{两族}}={}&-\frac{23}{120b^3}+\frac{62929}{21600b^2}
 +\frac{1}{b}\left(-\frac{5781989}{216000}+\frac{1021\pi^2}{4320}\right)\\
 &+\frac{4217060791}{19440000}-\frac{2621411\pi^2}{259200}
 +\frac{2665}{72}\zeta(3)\\
 &+b\left(-\frac{160270011953}{97200000}+
 \frac{273740701\pi^2}{2592000}+\frac{505261}{2160}\zeta(3)
 -\frac{1180999\pi^4}{172800}\right)+O(b^2).
\end{aligned}
\]
乘 16 并令 \(b=-\epsilon\) 得这两个族对 \(K_{3q;3}\) 的贡献。收缩图已含在上述两族之内。完整 FAf 还需要其余 50 个输入族。

## 逆传播子与最大切割

用齐次性令
\(p=s_{01}, q=s_{02}, f=s_{12}, p+q+f=1, x+y+r=1, v=1-x\)。
记圈的五个逆传播子为
\[
 D_0=L^2,\quad D_1=D_0+V_0,\quad D_2=D_1+V_1+p,\quad
 D_3=D_2+V_2+q+f,\quad D_4=V_3+1.
\]

[除法程序](../src/v20jpent_boxinput.py) 先在 [原始区域数据](../results/v20rvjet_region.jsonl.gz) 的未归一分子上逐一代入
\((L^2,V_0,V_1,V_2,V_3)=(0,0,-p,-q-f,-x-y-r)\)。
每步保留差商并检查多项式恒等式。五个差商整理为四个三角与一个普通盒。最高扇区只剩最大切割分子和标量
\[
 P=\Gamma(2-b)\int_{\Delta_3} (\alpha^T M\alpha/2)^{b-2}/\Lambda,\quad
 \alpha^TM\alpha/2=\alpha_0\alpha_2 p+\alpha_0\alpha_3+\alpha_1\alpha_3 f,\quad
 \Lambda=\alpha_0+v\alpha_1+r\alpha_2 .
\]
单纯形使用 \(\sum\alpha_i=1\)。记 \(D=(fx-pr-qy)^2-4pqry<0\)。取 \(X=p\) 保持 \(f,x,r\) 固定或取 \(X=r\) 保持 \(p,f,x\) 固定。令 \(J\) 的两行是常数一和 \(\Lambda\) 的系数行，解
\[
 A^TM+MA=-X\partial_XM,\qquad
 JA+X\partial_XJ=\begin{pmatrix}\rho&\beta\\0&\sigma\end{pmatrix}J.
\]
程序中 \(\beta\) 和 A 的非对角元先乘 D 存储。沿 \([A-(\rho+\beta\Lambda)I]\alpha\) 在单纯形作分部，得
\[
 X\partial_X P=[(1-2b)\rho-\sigma+\operatorname{tr}A]P
 +(1-2b)\beta\,B+\sum_i T_i[(A\alpha)_i].
\]
B 指去掉 \(1/\Lambda\)，\(T_i\) 指在 \(\alpha_i=0\) 上取带线性分子的面积分，均保留 \(\Gamma(2-b)\)。特别是 p 变化时 \(\operatorname{tr}A=-1\)。


固定能量和两个内不变量时，探测器对 \(ij\) 的权乘角测度正比于
\[
 (-D)^{b-1/2}\,(x_i x_j)^{1+3b}s_{ij}^{-3b}\,dx\,dr\,dp\,df.
\]
最高扇区的齐次解正比于 \((-D)^{1/2-b}[fpr(1-x-f)]^{b-1}\)。Gram 的幂相消。测量 12、02、01 依次选 \(p,r,p\)。把切割分子含外分母记成 W，令 R 由逐项替换
\[
 X^n\longmapsto\frac{X^n}{n+\ell b+\delta},
 \qquad(\ell,\delta)=(1,0),(4,1),(-2,0)
\]
得到。在外部相空间中对 X 的全导数积分，便可把 \(W P\) 换成
\(-R[(1-2b)\beta B+\sum_i T_i]\)。
对各端点先以幂次延拓推导。Gram 边的边界用 \(b>1/2\) 一侧再延拓；若各幂次的绝对收敛域不能同时满足，先用独立参数正则。两个 FAf 族中 W 都是所选变量的多项式。

## 分部后五种积分

[普通盒](../src/v20rvjet_apent.py) 与 [收缩 1](../src/v20rvjet_ix.py) 用相对球面余弦的条件分布。其余三角对 \(\nu,\eta,A\) 的约定见 [区域推导](v20rvjet.md)，核为 \(\Gamma(A-b)F_\alpha^{b-A}\alpha^\nu\Lambda^{-1-\eta}\)。下列 i 从零数起。

* [收缩 2](../src/v20jpent_tri.py) 中 \(F_\alpha=\alpha_3(\alpha_0+f\alpha_1),\ \Lambda=\alpha_0+v\alpha_1\)。取 \(s=\alpha_0+\alpha_1,\lambda=\alpha_1/s\)，s 给 Beta 函数。

  余下为
  \[
  \int_0^1 d\lambda\,\lambda^{\nu_1}(1-\lambda)^{\nu_0}
       (1-t\lambda)^{b-A}(1-x\lambda)^{-1-\eta},\qquad t=1-f .
  \]
  换 \(x=t(1-u)/(1-tu)\) 后落在六维 \(\lambda\) 方程的三个分量上。Gram 逆幂使球面平均的维数降低 2，可用 \({}_2F_1(a,c;b;u)=(1+\theta_u/b){}_2F_1(a,c;1+b;u)\) 回代。独立路径 [球面递推](../src/v20jpent_alltwo.py) 在原维数下对角变量作分部。两种路径的结果均逐阶核对。
* [收缩 0](../src/v20jpent_zero.py) 中 \(F_\alpha=f\alpha_1\alpha_3,\ \Lambda=v\alpha_1+r\alpha_2\)。取 \(s=\alpha_1+\alpha_2,\lambda=\alpha_1/s,\ w=r/v\)。去除 s 的 Beta 因子和外幂后，需要
  \[
  I_{n,k}=\int_0^1\frac{\lambda^{b+n-1}d\lambda}
       {[\lambda+w(1-\lambda)]^k},\qquad
  J=bw I_{0,1}=b w^b(1-w)^{-b}B_{1-w}(b,1-b).
  \]
  这里 \(dJ=b[J\,d\log w+(1-J)d\log(1-w)]\)。
  令 \(z=p/t\)，则
  \[
  \Delta=4u(1-u)w(1-w)-(z-u-w+2uw)^2,\qquad
  D=-\left(\frac{t(1-t)}{1-tu}\right)^2\Delta .
  \]
  携带 \(J\) 和探测器角权的列向量 G 满足 \(dG=(P\,d\log w+Q\,d\log(1-w))G\)，必要时先对 \(z,w\) 同时作反射。记 \(Y_a=\int dw\,[w(1-w)]^b G(w)\langle z^a\rangle\)，球面平均用归一的 \(\Delta^{b-1/2}dz\)，\(W_a\) 另插入 w。取 \(\tau=u(1-u),\ K=1+a+2b+P+Q\)。用球面拉普拉斯算符和 w 分部可得
  \[
    \tau Y_a''+(1+b)(1-2u)Y_a'=a(a+b)Y_{a-1}-a(a+1+2b)Y_a,\quad
    (K+1) W_a=(1+b+a+P-au)Y_a-\tau Y_a'.
  \]
  对 \(\Delta^{-1}\) 另用 z 的全导数，得
  \[
  4(2b-1)\tau w(1-w)\langle z^a/\Delta\rangle=
      (2b+a)\langle z^a\rangle-a(u+w-2uw)\langle z^{a-1}\rangle .
  \]
  这组关系生成所有整数移位。遇 u 端点共振时先将幂次平移 \(\delta b\)，对 dlog 方程联立展开 \(\delta^{-1},\delta^0\)，合并后取常数。下节另给无需该共振处理的独立校验。
* [收缩 3](../src/v20jpent_eik.py) 中 \(F_\alpha=p\alpha_0\alpha_2,\ \Lambda=\alpha_0+v\alpha_1+r\alpha_2\)。本项改用 \(t=1-r,\ x=t(1-u),\ y=tu\)。记
  \(l=1+\nu_0-A+b,\ m=1+\nu_1,\ n=1+\nu_2-A+b,\ k=1+\eta,\ D_\lambda=l+m+n-k\)。
  用 Dirichlet 积分可得
  \[
  \frac{\Gamma(A-b)p^{b-A}\Gamma(l)\Gamma(m)\Gamma(n)}
       {\Gamma(k)\Gamma(D_\lambda)}
  \int_0^1d\lambda\,\lambda^{k-1}(1-\lambda)^{D_\lambda-1}
       (1-x\lambda)^{-m}(1-t\lambda)^{-n}.
  \]
  用 \(g=(1-\lambda)^{2b}(1-t\lambda)^{-b},\ Y_z=b\int_0^1 g\,d\lambda/(\lambda-1/z)\) 表出整数移位。满足 \(2Y_1-Y_t=-1\)，
  \[
  dY_t/b=(1+Y_t)d\log r-2Y_t d\log t,\qquad
  dY_x/b=-Y_x d\log x-Y_t d\log t+(1-Y_t+2Y_x)d\log(1-x)+(Y_t-Y_x)d\log y .
  \]
  \(t=0\) 时 \(Y_x=Y_t=0\)。


## 在三角不等式边界上的 Kummer 积分

固定 \(X=(r,y,x)\)，令 \(s=(p,q,f),\ \alpha_i=A_i b+n_i,\ h=1+b-g\)，其中 g 表示 \(D^{-g}\) 的指数，取 0 或 1。三种测量的 A 为 \((1,0,-3),(1,-3,0),(-2,0,0)\)，使 \(k=2h+\sum_i\alpha_i=2-2g+\sum n_i\) 为整数。设 \(M={}_1F_1,\ C_b=\Gamma(1+b)/(4^b\sqrt{\pi}\Gamma(1/2+b))\)，则
\[
\begin{aligned}
 &\int_{D<0} dp\,dq\, C_b(-D)^{b-1/2}D^{-g}
       \prod_i s_i^{\alpha_i}\\
 &\quad=d_g\,\frac{\Gamma(h)(xyr)^{h-1}}{\Gamma(k)}
       \left[\prod_i\frac{\Gamma(h+\alpha_i)}{\Gamma(h)}\right]
       \int_0^\infty dT\,T^{h-1}e^{-T}\prod_i M(-\alpha_i;h;X_iT),
 \qquad d_0=1,\quad d_1=-\frac{b}{4b-2}.
\end{aligned}
\]
左侧取 \(f=1-p-q\)。推导先把尺度 \(\sum s_i\) 的 delta 函数换成 Laplace 权，给出 \(1/\Gamma(k)\)。再以 \((rp,yq,xf)\) 作为两个 \(2h\) 维欧氏向量的模平方及其距离平方，所生的 Jacobian 正比于 \((-D)^{h-3/2}\)。对于一般复维数，先在收敛域操作，再按亚纯函数延拓。用卷积的 Fourier 表示将三个因子分离，径向 Fourier 核展开积分，利用 Kummer 变换及 \(\sum X_i=1\) 即得右式。对收缩 0 类似地改用 \(X=(x,r,y)\)，将探测器的编号映至 \((2,0,1)\)。

[程序](../src/v20jpent_kummer.py) 对分母参数先用 \(M(a;b;z)=(1+\theta_z/b)M(a;1+b;z)\)，对分子参数作邻接递推，归到
\[
 W_{i,s}=M(s-A_i b;1+b;X_iT),\quad s=0,1,\qquad
 \theta_T W_i=(b C_i+X_iT\,{\rm diag}(0,1))W_i,\quad
 C_i=\begin{pmatrix}A_i&-A_i\\1+A_i&-1-A_i\end{pmatrix}.
\]
把 \(C_i\) 提升到三重张量积，令 \(M_0=1+\sum C_i\)，用子集 I 的指示函数作二进制下标。对
\[
 Z_{I,m}=\frac{b}{\Gamma(1+b)}{\rm FP}\int_0^\infty
        dT\,T^{b+m-1}e^{-T}\prod_i W_{i,I_i}
\]
作 T 分部，得到
\[
 (1-\sum_{i\in I}X_i)Z_{I,m+1}
   =[(m+b M_0)Z_m]_I-b{\cal D}_{I,m}.
\]
\(\mathcal D\) 是 \(T^{b+m}e^{-T}\prod W_{i,I_i}/\Gamma(1+b)\) 在正无穷远渐近展开的常数项。由
\[
 M(a;c;z)\sim\frac{\Gamma(c)}{\Gamma(a)}e^z z^{a-c}
    \sum_{l\ge0}\frac{(c-a)_l(1-a)_l}{l!z^l}
\]
取所需阶即可。特别地 \((M_0 Z_0)_{111}=\mathcal D_{111,0}
 =\Gamma(1+b)^2\prod_i X_i^{-b(1+A_i)}/\Gamma(1-A_i b)\)。
当 k 是非正整数，先让 k 偏移一小量，再消去 \(1/\Gamma(k)\) 的零和无穷远积分的极点，得到 \((-1)^{-k}(-k)!\) 乘相应常数项。对 k 为正整数的情形，真正需要积分的余项收敛，分拆所引入的有限部依赖在合并后消去。

七个真子集 I 满足
\[
 dZ_{I,0}=b\sum_i(C_i Z_0)_I d\log X_i
  -b(M_0Z_0)_I d\log(1-\sum_{i\in I} X_i).
\]
三位全为 1 的分量，在 \(|I|=2\) 时因补集只有一个元素而相消。其余 I 不与它耦合。程序还对所有角积分输出检查第八分量系数为零。


以收缩 3 为例，先 \(t\to0\) 再 \(u\to0\) 的正则化初值可从 \(T\sim1,1/t,1/(tu)\) 三段求出。各段以渐近幂替换大参数的 Kummer 函数，余下单个 Kummer 的 Laplace 积分在自变量 1 处由 Gauss 等式给出。取 \(A_i=(A,M,Z)\)，记 \(g(a)=\Gamma(1+ab)\)，
\[
 U=\frac{g(1)g(A)}{g(1+A)},\quad
 V=\frac{g(1)g(1+A+Z)}{g(1+A)g(1+Z)},\quad
 C=\frac{g(1)^2}{g(-A)g(-M)g(-Z)}.
\]
若 \(I=(a,c,d)\)，初值为
\[
 Z_{I,0}^{\rm ini}=
 \begin{cases}
 U,&a=0,\\[2pt]
 \dfrac{1+A}{A}U-\dfrac{V}{A}
       \left(\dfrac{1+Z}{1+A+Z}\right)^d-\dfrac{d\,C}{1+A+Z},&a=1.
 \end{cases}
\]
与三维 \(\lambda\) 方程直积后，先对 u 分部，所得 t 方程的字母为 \(0,1,1/2\)。按实部分支做端点正则化。这个过程在 [末端积分程序](../src/v20jpent_final.py) 中实现。

## 核对及使用范围

[独立检验](../src/v20jpent_check.py) 对两条参数分部逐项验证矩阵恒等式。对非整数 b，将七维初值用 Frobenius 级数送到 \(t=0.44,u=0.28\)，与直接计算的 Kummer 积分比较。另用未移位的积分核核对降维表达式，在 \(b=0.127\) 的最大归一差低于 \(10^{-13}\)。\(b=0.009\) 的球面递推与 Gauss–Jacobi 积分相差不到 \(4\times10^{-12}\)。这些检验在系数抽取前进行，[原数值](../results/v20jpent_check.json) 保留了所选点和各分量。

收缩 0 有 [七维 Kummer 解](../src/v20jpent_allzero.py) 和球面解两条路径，收缩 2 也有两条路径。两族这四组对照均从 \(b^{-6}\) 至 \(b^1\) 逐项符号相等。上述检验覆盖分部、角积分、初值和展开机制，未提供完整五线积分的独立端到端数值。


## 前三色的 48 个五边形

[完整多项式除法](../src/v20jpent_full.py) 保留所有张量圈动量，二次项的高斯收缩对应 \(A\mapsto A-1\)。若 W 含 \(q^{-1}\)，取其在 \(p=1-f\) 的单极点留数，其余按幂次原函数分部。对 r 同理，分母 \(y,1-r,1-y\) 产生三个根 \(v,1,v-1\)。15 个族的三种测量余项都为零，详见 [完整 15 族](../results/v20jpent_answer.json)。另 [33 族的五个收缩](../results/v20jpent_lower33.json) 需另加最高切割余项。

把三个颜色依次排列为 FFF、FFA、FAA，对各自的剩余有理分子求和，逐点有
\[
 W_{\rm FFF}+2W_{\rm FFA}+4W_{\rm FAA}=0,\qquad
 W_{\rm FFF}-2W_{\rm FAA}=0\quad(j=0,2).
\]
这里的 W 仅指扣去已分部项后的余式。第一式在所有测量上成立。可直接以 \(q=1-f-p,\ y=v-r,\ x=1-v\) 代入，再通分验证，见 [颜色投影程序](../src/v20jpent_project.py)。所以 48 族还需两个函数，写作
\[
  (\delta_{\rm FFF},\delta_{\rm FFA},\delta_{\rm FAA})
      =(2,-3,1)U+(1,-1/2,0)V.
\]
V 只需 02 测量，U 为 FAA 余项。两条独立的投影分别是 \((1,2,4)\) 和 \((1,0,-2)\)，[投影结果](../results/v20jpent_projections.json) 均完整包含全部 48 族。


引入 \(H_\sigma(z)={}_2F_1(1,\sigma b;1+\sigma b;z)\)。由幂级数得
\(dH_\sigma=\sigma b[(1-H_\sigma)d\log z-d\log(1-z)]\)。
于是外部相空间分部的非多项式原函数也有闭式，
\[
 (p\partial_p+\sigma b)^{-1}\frac1q
     =\frac{H_\sigma(p/(1-f))}{\sigma b(1-f)},\qquad
 (r\partial_r+1+4b)^{-1}\frac1{r-r_0}
     =\frac{1-H_4(r/r_0)}{4b r}.
\]
第一式的 \(\sigma=1,-2\) 分别用于 12、01，第二式的 \(r_0=1,v,v-1\) 用于 02。对 V 只剩 \(r_0=1\)，且
\[
 {\rm Res}_{r=1} W_V =
    (1+b)\frac{(b-3)v(v-1)-2}{v-1}.
\]
[V 源项](../src/v20jpent_rpole.py) 和 [U 源项](../src/v20jpent_last.py) 均已含分部的负号、系数与 Gram 逆幂，保留圈的 Gamma 函数和探测器由下游统一乘入。

对 02 余项，收缩 0 和 3 的所有角积分可直接判零。上面 Kummer 表示的整数 \(k\le0\)，且至少有一个 Kummer 因子为多项式，故正无穷处无抵销 \(e^{-T}\) 的全指数支。此时 Gamma 零没有极点补偿。程序逐项检查了 [V 的 16 种幂次](../src/v20jpent_r03.py) 和 U 的收缩 0 共 245 项。


## 02 余式中收缩 2 的旧条件角计算

本节保留用于定位旧表差异。最终值与复算方式见文末的直接横向积分。

沿用 \((t,u,w,z)\) 变量，令 \(\omega=(1-tu)/(1-t)\)。[三类新角核](../src/v20jpent_l2.py) 分别含 \(H_4(w)-1,\ H_4(w/(1-\omega)),\ H_4(w/\omega)-1\)。球面条件矩只需
\(\langle(1-z)^{-3b}\rangle\) 和 \((1-u-w)\langle(1-z)^{-3b-1}\rangle\)。把它们与角核及单位列作张量积，以 \(b\int dw/(w-w_i)\) 的矩作基。取 \(w_i=0,1\) 以及相应的移动根，另一个 \(w_i=1-u\) 的矩用总导数消去。移根分部的差分见 [条件核实现](../src/v20jpent_rw.py)。

\(H_4(w)-1\) 在 \(w\to1\) 渐近为 \(-4b\log(1-w)-4b[\psi(1+4b)+\gamma_E]\)。第一项可对无质量横向泡图中的 \((1-w)^{Cb}\) 以 \(-4\partial_C\) 生成。在 \(C=1\) 的零点也须先求导。对于 \(H_4(w/\omega)-1\) 须另加 \(1-w\sim t\) 区域，新增核为 \(-4b\log[1+t(1-u)/(1-w)]\)。积分用
\(\int_0^\infty s^{z-1}\log(1+1/s)\,ds=\pi/(z\sin\pi z)\)。再对 u 作端点矩时，还需 \(u\sim1-w\sim t\) 区域，其无质量泡图留下的幂为 \(z=(2-3)b=-b\)。


对 \(H_4(w/(1-\omega))\)，把 w 幂次改成 \(w^{(4+\delta)b}\)。硬区域给
\(S_4(\omega-1)^{4b}w^{-4b}\)，其中 \(S_A=\Gamma(1+Ab)\Gamma(1-Ab)\)。在 \(w=(\omega-1)s\) 区域的对数矩系数为
\(b\int_0^\infty ds\,s^{A b-1}H_4(-s)=4S_A/[A(4-A)]\)。
与前项的 \(1/\delta\) 抵销。留下的常数包括 \(S_4/4-\partial_A S_A|_4\)。

三类核在 \(t=.34,u=.43\) 的 [递推初值与直接积分对照](../results/v20jpent_tcheck.json) 中，\(b=.005\) 最大误差小于 \(1.7\times10^{-12}\)，\(b=.0025\) 小于 \(1.4\times10^{-14}\)。[末层检验](../src/v20jpent_halves.py) 以 \(t=s/(1+s)\) 和 \(t=1/(1+s)\) 分别覆盖两个半区，确证 \(t=1/2\) 的表观奇点无留数。与直接按 \(0,1,1/2\) 字母积分的结果相减，两支 [每一阶都为零](../results/v20jpent_halves.json)。

## 收缩 1 的最后两个测量

把 [立体投影](../src/v20jric_p.py) 的六重积分记为 \(X,Y,a,d,h,c\)。[相容图](../src/v20jpent_linear.py) 依次消去变量，在每一步把一次多项式的首项、常数项和相容因子对的结式分解。无关当前变量的因子保留单元素标签。对探测器 12 取 \(d,X,Y,h,c,a\)，对 01 取 \(d,c,Y,X,h,a\)。[每层的根及相容关系](../results/v20jpent_linear.json) 表明只在最后一层出现 \(a^2+a+1\)，无需变系数的平方根。相容图给出可能的奇点，上界中的一部分在实际积分中消去。


记 \(B=(1+a)(1+X+Y)/a\)。取 \(u=d/(1+a+d)\) 后 d 积分为
\[
 \frac{(1+a)^{1-b}}{a}\,{\rm B}(b,b)\frac{1+(B-1)g}{B},\quad
 g=\frac{1}{{\rm B}(b,b)}\int_0^1\frac{u^{b-1}(1-u)^b}{1+(B-1)u}\,du.
\]
其方程为
\(dg=b[(g-1)d\log B+(1-2g)d\log(B-1)]\)，大 B 时取非整数幂支
\(g\sim B^{-b}\Gamma(2b)\Gamma(1-b)/\Gamma(b)\)。

[切向初值](../src/v20jpent_seed.py) 对每个移动根取剩余各参数趋零时的首单项式，按尺度分段。各段把较小的根并入零，较大的根暂时省略。本段的根仅为 \(\pm1\)。只有负根时，令 \(x=s/(1-s)\)，使用 \(0,1\) 的正则化传输。遇正根时，分成 \(x=s\) 与 \(x=1/s\) 两段，先检验正根处的留数矩阵作用于切向向量为零。各段合并只保留首尾的逆矩阵补偿，在零特征子空间中单独保留常数边界。对 12 的末端，\(a=x/(1-x)\) 后的附加字母为 \(-1,1/2\)，[程序](../src/v20jpent_te0.py) 对每一层的种子验证二次字母矩阵均为零，到权六时混用两种附加字母的相关矩阵乘积也为零。权七另行保留混合符号，最后投影中消去。[有理权递推](../src/v20jpent_finala.py) 保留高阶极点带来的端点次幂系数。运行 [回归测试](../tests/v20jpent_test.py) 可检查独立 Beta 商、两个颜色恒等式和所有原始分子分部的有理点对照。


## 收缩 1 的独立最高两极检验

对 12 和 01 测量，立体投影后取 \(K=k^2,\ A=1+K/Y+(k-e)^2/X\)，Euler 参数必须按
\[
 \frac{H_\sigma(p/(1-f))}{1-f}
 =\sigma b A\int_0^1\frac{t^{\sigma b-1}}{1-t+K/Y}\,dt .
\]
采用分母 \(c+K/Y\) 则权为 \((1-c)^{\sigma b-1}\)。若在换元后误用 \(c^{\sigma b-1}\)，会产生非零的五重极。

[扇区程序](../src/v20jpent_poles.py) 独立取 \(t=c/(1+c)\)，把六个变量 \(X,Y,a,d,h,c\) 都放在正半轴。定义
\[
 H=1+h,\quad S=1+X+Y,\quad V=1+c,\quad
 C=(1+a)V+h,\quad U=HX+Y,\quad D=CU+HV,\quad L=CY+HV.
\]
与 [六参数式](v20jric_p.md) 对比，单项式的 \(D^m L^y\) 改为 \(D^m L^y V^{-m-y-1}\)。\(V\) 的非整数幂因 \(\sigma=3\delta-2\) 消去。将正多项式都提出各个扇区的主单项式后，
\[
 |\det M|\prod_i x_i^{p_i+b B_i}\,d\log x_i\ F(x;b)
\]
是各项的形式。六重极只取 \([x^{-p}]F_0/\prod_i B_i\)，五重极同时取 \(F_1\) 的同阶系数和各条棱的一维有限部。后者取其它五个方向的系数后，只须精确积分
\(\mathrm{FP}\int_0^1 x^{r-1}(1+x^d)^k dx\)，对整数 \(k\) 递推，末项化为两个 digamma 之差。用 \(a^{\eta b}\) 和 \((ac)^{\eta b}\) 两个外部正则对可能的零斜率取常数项。两者共同保留了 \(h\) 的未移位幂次，不任意平移内部 Gaussian 参数。

[检验结果](../results/v20jpent_sectors.json) 中 12 的 2440 个扇区和 01 的 1816 个扇区均得 \([b^{-6}]=[b^{-5}]=0\)，两种正则的 \(\eta^{-1}\) 亦均为零。这一检查只针对这两阶。把额外正则直接乘到已经积分后的内部 \(h\) 轴会改变零斜率面的延拓。例如按 \(X,Y,a,d,h,c\) 顺序给幂次 \((1,2,3,5,7,11)\eta b\)，两项的五重极常数均变为 \(-7/720\)。这一变形不用于四维物理结果。

## 收缩 2 的直接横向积分与最终装配

最终使用 [横向直接法](../src/v20jpent_xr.py) 计算 02 的收缩 2。把原标号 0 与 2 互换，记 \(X=r/x,\ Y=y/x,\ S=1+X+Y\)，\((p',q',f')=(f,q,p)\)。取 \(a=\alpha_1/\alpha_0,\ d=\alpha_3/\alpha_0\)。两种圈分子 \(\alpha_0,\alpha_1\) 贡献的额外因子为 \(1,a\)。现在
\[
 F=\alpha_3(\alpha_0+f\alpha_1),\qquad \Lambda=\alpha_0+(1-x)\alpha_1.
\]
因而 d 积分直接给
\[
 \int_0^\infty\frac{d^{b-2}(1+a+d)^{1-2b}}{1+a(1-x)}\,dd
   =B(b-1,b)(1+a)^{-b}\frac S{D_0},\quad D_0=1+(1+a)(X+Y).
\]
其余横向积分按 [高斯展开](v20jric_rpole.md) 中的 \(J=2-n-q-m\) 终止。非整数公共幂为
\[
 \left[\frac{X^4 Y D_0^2}{S^8(1+a)(1+(1+a)X)^3}\right]^b.
\]
两个颜色方向均用单位核与 \(H_4(s)-1\) 的基，后三种参数为
\(s=X/S,\ X/(X+Y),\ -X\)。设 \(\theta=H_4(s)-1\)，则
\(d\theta=-4b[d\log(1-s)+\theta d\log s]\)。若先积 Y，第二种参数在 Y 趋零时还须计入常数
\(-4b[\psi(1+4b)+\gamma_E]\)。余下的末轴只有 \(a,1+a\) 两个字母。

对两个颜色方向的六组输入，X、Y 互换积分顺序后逐阶精确相等。另一次独立运算在积分前合并两种圈分子，先约去 \(\alpha_0+f\alpha_1\)，这六组也逐阶相等。两种旧条件角计算虽然通过了同一切向初值下的半区检验，在 \(H_4(r)-1\) 的两支上均与横向法不符。从 \(b^{-2}\) 起，FAA、FFF−2FAA 两个方向的新值减旧值分别为 \(1/2,9/4\)。其它三组旧条件角值与横向法逐阶相等。[完整差表](../results/v20jpent_xrcheck.json) 由 [测试程序](../tests/v20jpent_xrcheck.py) 生成。旧的两个 H 表仅用于追溯该差值。

[最终三色表](../results/v20jpent_all48.json) 的 \(A_{3,\mathrm{RV}}(b)\) 已包含全部 48 族的下级收缩和最大切割余项，未乘 16。\(b^{-6},b^{-5}\) 全消，\(b^{-4}\) 按 FFF、FFA、FAA 的顺序为 \(1/3,11/72,-127/288\)。所有非零系数到 \(b^1\) 只用有理数、\(\pi^2,\zeta(3),\zeta(5)\) 及其乘积。可在其它收缩表生成后依次运行下列命令。

~~~text
python src/v20jpent_sectors.py
python src/v20jpent_xr.py all
python src/v20jpent_project.py
python src/v20jpent_sumlast.py
python tests/v20jpent_test.py
python tests/v20jpent_xrcheck.py
~~~


## 硬掩码 11、13 在收缩 2 中的坐标修正

在原标号下用 \(t=1-f,\ p=tz,\ q=t(1-z)\) 及
\[
 x=\frac{t(1-u)}{1-tu},\qquad r=\frac{(1-t)w}{1-tu},\qquad
 y=\frac{(1-t)(1-w)}{1-tu},\qquad\omega=\frac{1-tu}{1-t}.
\]
若反向排序和可选的女儿交换之后，外幂为 \((1-r)^d\)，则
\[
 (1-r)^d=(1-t)^d(\omega-w)^d(1-tu)^{-d}.
\]
旧映射漏掉了末因子。因 \(d=-1\) 时其修正是 \(1-tu\)，不能由统一归一化常数吸收。受影响的是七种外分母
\((3,3,11),(3,9,11),(3,10,11),(3,11),(5,9,13),(5,12,13),(5,13)\)，计三色共十八条。未改动原始五体迹、量纲约定或最大切割源项。

[更正坐标映射](../src/v20jpent_cross.py) 生成的新表的文件名均以 cut2fixed.json 结尾。原有的 cut2all.json 在这七种掩码下只用于历史对照。[修正前汇总](../results/v20jpent_pre11.json) 和 [全部差值](../results/v20jpent_delta11.json) 保留了各行的追溯关系。[回归测试](../tests/v20jpent_auditfix.py) 在两个独立的有理点对 4286 个坐标单项作交叉计算。还把 E 含 11 的三个 FFF 族逐探测器、逐幂次分离。带逆 Gram 的 72 个数与[直接高斯约化](../src/v20jpent_auditi2.py) 逐阶相等，不带逆 Gram 的 72 个数与[另一套横向积分](../results/v20jreik_i2.json) 逐阶相等。两组都包含零值。

对应 \(A_{3,\mathrm{RV}}\) 的更正为

|颜色|四重极增量|三重极增量|
|--|--:|--:|
|FFF| \(11/160\) | \(49/150\) |
|FFA| \(119/1440\) | \(-308419/172800\) |
|FAA| \(-337/5760\) | \(56039/69120\) |

其中 FFF 的四重极由 \((3,11),(3,9,11),(3,10,11)\) 各给 \(7/120,19/80,-109/480\)。乘 16 后总增量为 \(11/10\)。以上数值由坐标更正后重算得到。

### 单独复核收缩 0

[程序](../src/v20jpent_auditi0.py) 保留同样的三个 FFF 外掩码，取 12 角为参考，\(K,V\) 和 A 如收缩 2 的直接横向积分。带 \(G^{-1}\) 的项中，A 的净幂 \(2-n_p-n_f\) 为非负整数，且 \(n_p\ge0\)。测量权至多只剩一个带非整数幂的平方距离。因此横向积分逐项无尺度。不带 \(G^{-1}\) 的项均有 \(p^{-1}\)，只有探测 02 时 \(K^{-3b}V^{-1}\) 是非零泡图，角积分为
\[
 \frac{\Gamma(1-2b)\Gamma(b)\Gamma(2b)}{\Gamma(3b)\Gamma(1-b)}.
\]
再令 \(a=r/y,\ Y=x/y\)，圈参数中 \(\lambda=\alpha_1/(\alpha_1+\alpha_2)\)。唯一的参数函数
\[
 J=b a\int_0^1\frac{\lambda^{b-1}}{a+\lambda}\,d\lambda
\]
满足 \(dJ=b(J\,d\log a-d\log(1+a))\)。将 \(Y,a\) 的积分按此二维系统递推。[三个掩码的 24 个差值](../results/v20jpent_auditi0.json) 均为零。

### 未分部五线核的主项

[辅助核验](../src/v20jpent_auditpole.py) 独立处理 FFF 最大切割余项的探测器 12、01。令 \(p+q+f=1\)、\(v=y+r\)。在 \(\alpha_0+\alpha_1=1\) 规范取 \(\alpha_0=\beta,\alpha_2=s t,\alpha_3=s(1-t)\)，设
\(K=v+x\beta,\ B=f+(1-f)\beta,\ z=\beta p/B,\ c=rt/K\)。
标量核为
\[
 \Gamma(2-b)\int_0^1 d\beta\,dt\,
 \frac{B^{b-2}[1-(1-z)t]^{b-2}}{K}
 \int_0^\infty \frac{s^{b-1}(1+s)^{1-2b}}{1+cs}\,ds.
\]
主阶只保留 s 接近零的 \(1/b\) 与大 s 的
\(\pi c^{b-1}/\sin(\pi b)\)。在 \(0<b<1/3\) 时两项之外的差由常数乘 \(1+|\log c|\) 控制，可对 \(s<1\) 和 \(s>1\) 分别用一次余项估计。第一支的 t 积分为 \(z^{b-1}(1-z^{1-b})/[(1-b)(1-z)]\)。第二支的 t 积分带 \(t^{b-1}\)，两个端点分别给 \(1/b,z^{b-1}\) 的首项。三角不等式的加权平方形式保证 \(f\le v\)，所以 \(\beta=f u\) 后 \(K/v\) 在 \(u=O(1)\) 时有界。取端点主项，得到
\[
 b^2 P_{\mathrm{lead}}=\frac{(pf)^b}{pf}
  \left[\frac1v+\frac{(r/v)^b}{r}
   +\frac{p^{1-b}(r/v)^b}{r}\right].
\]
把三条内角逐一取到共线面，在最大能量规范下用三个剩余正变量的单项式扇区提取极点。程序对每一项核实可贡献的扇区都只有两个对数面，包含一个共线极限，没有幂次发散或三面同时共振。[逐掩码结果](../results/v20jpent_auditpole.json) 相加分别为 \(77/120,-3/8\)，与分部后下级源项的总值一致。探测 02 中未合并的最高切割分子有额外的能量幂次发散，不能直接套用这项检验。

复算旧映射和新映射的差值及其独立核验可执行

~~~text
python src/v20jpent_cross.py run
python src/v20jpent_cross.py
python src/v20jpent_assemble.py
python src/v20jpent_project.py
python src/v20jpent_sumlast.py
python src/v20jpent_auditi0.py
python src/v20jpent_auditi2.py
python src/v20jpent_auditold.py
python src/v20jpent_auditfix.py
python src/v20jpent_auditpole.py
python tests/v20jpent_auditfix.py
~~~
