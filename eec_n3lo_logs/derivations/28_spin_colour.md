# 28　一个有颜色、有分子的六阶 QCD 收缩

[第 27 节](27_scalar.md)留下两个疑问。指定角分支是否被颜色投影杀掉？协变规范分子的零点是否足以让整个答式消失？对[第 26 节](26_double_soft.md)的变体和下列夸克流，两个问题的答案都是否定的。

在第 27.1 节的约定下，另将颜色、共同的费米子符号和顶点整体符号提出。取 \({\rm tr}\,\mathbf1=4\)，电流投影为 \(-g^{\mu\nu}+Q^\mu Q^\nu\)，\(Q=Q_{\rm tot},\ Q^2=1\)。规定三胶顶点的有序张量为
\[
 V_{\alpha\beta\rho}(p,q,r)=
 g_{\alpha\beta}(p-q)_\rho+g_{\beta\rho}(q-r)_\alpha+
 g_{\rho\alpha}(r-p)_\beta .
\]
全部动量流入顶点，标量部分使用 Feynman 规范。对下述固定带标号收缩和两条固定有向测量边，所选分支给出
\[
 \boxed{\displaystyle
 z^{\,1+11b}\left[\frac{8}{55125\,b^6}+O(b^{-5})\right].}
 \tag{28.1}
\]
这是按独立幂分辨后再取物理边幂的两切口系数，单位同第 27 节。单独的图、所选分支和去掉公因子的数值都不具有规范不变性。单靠这个六阶极点，不能认定完整角谱有六次对数。

## 28.1　同一条夸克流在两种接法中的色因子

取闭合夸克线 \(L-F-W-V-G-R-J-P-H-N-L\)。余下都是胶子。令 \(B_c,C_c,D_c,h_c,M_c,j_c\) 分别为 \(FZ,GX,XZ,e_Q,e_S,QJ\) 的颜色。用 \(1,2,x,y\) 表示两条测量边、\(SV,SX\) 的颜色。采用 \({\rm tr}(t^at^b)=\delta^{ab}/2\)，沿夸克线记 \({\rm tr}(abc\cdots)={\rm tr}(t^at^bt^c\cdots)\)。两图的三胶颜色乘积为
\[
  \mathcal C=f^{h_cj_c2}f^{B_cD_c2}f^{D_c C_c y}f^{M_c x y}.
\]
在每一项中对所有胶子颜色求和。若 \(N=N_c\)，则
\[
 \begin{aligned}
 \mathcal C\,{\rm tr}(B_c\,1\,x\,C_c\,j_c\,1\,h_c\,M_c)&=0,\\
 \mathcal C\,{\rm tr}(B_c\,1\,x\,C_c\,j_c\,1\,M_c\,h_c)
                   &=\frac{N(N^2-1)(N^2-3)}{64}.
 \end{aligned}
 \tag{28.2}
\]
第一行是原图，第二行是变体。第二行在 \(N=3\) 为 \(9/4\)，未除 Born 色迹。式 (28.2) 可由
\[
 f^{abc}=-2i\,{\rm tr}([t^a,t^b]t^c),\qquad
 \sum_a t^a_{ij}t^a_{kl}=\tfrac12(\delta_{il}\delta_{jk}-N^{-1}\delta_{ij}\delta_{kl})
\]
直接展开。四个交换子和十次 Fierz 消去共 \(2^{14}\) 项，按闭合指标环数减去第二项的使用次数收集 \(N\) 幂，整体因子是 \((-2i)^4 2^{-10}=1/64\)。[程序](../src/spin_colour.py)另用显式生成元作了两次独立收缩。原图这个零只约束该流。

## 28.2　共线矩阵不能在取迹前全部置为平行

沿用第 27 节记号，令 \(j,k'\) 是两条未测共线动量，\(P_c=j+k'\)，\(s=P_c^2=z\Delta+O(z^2)\)。它们的首项为 \(Jn,Kn,En\)。在 \(Q\) 顶点，三条动量按 \(e_Q,QJ,QZ\) 依次为 \(k'+p_2,-k',-p_2\)。为看清最低非零阶，先保留 \(j,k'\) 的小夹角。由 Clifford 代数，
\[
 \begin{aligned}
 &\slashed P_c\gamma_\alpha\slashed j\gamma_\beta\slashed P_c
  V^{\alpha\beta}{}_\rho(k',-k',0)\\
 &\qquad =-4h\,s\, k'_\rho\slashed k'
        -2s\big(j_\rho\slashed P_c+P_{c,\rho}\slashed j
                   -(P_c\cdot j)\gamma_\rho\big)\\
 &\qquad =-4z\Delta\,(hK^2+EJ)\,n_\rho\slashed n+O(z^{3/2}).
 \end{aligned}
 \tag{28.3}
\]
第一项用到 \(\gamma_\alpha\slashed j\gamma^\alpha=-2h\slashed j\) 与 \(\slashed P_c\slashed j\slashed P_c=s\slashed k'\)。后两项用 \(\slashed P_c\slashed k'\slashed j=s\slashed j\) 和逆序等式。

还需检查在 (28.3) 之前取出两处软发射因子会不会漏掉 \(O(z)\) 的修正。设 \(H,P\) 顶点分别和外向量 \(\eta,\lambda\) 收缩。完整的开链是
\[
 \begin{aligned}
 &(\slashed P_c+\slashed p_1+\slashed p_2+z\slashed M)
    \gamma_\alpha
   (\slashed j+\slashed p_1+z\slashed M)\slashed\eta
   (\slashed j+\slashed p_1)\slashed\lambda\slashed j
   \gamma_\beta\slashed P_c\,
   V^{\alpha\beta}{}_\rho(k'+p_2,-k',-p_2).
 \end{aligned}
\]
先把显式软修正置零，中间化为
\((2j\cdot\eta)(2j\cdot\lambda)\slashed j\)。单个软修正本身已有 \(z\)，其余动量只需取平行值。\(p_i\) 首项平行于 \(n\)，故所有只换入 \(p_i\) 的项由 \(\slashed n^2=0\) 或 \(n_\alpha n_\beta V^{\alpha\beta}{}_\rho\propto n^2\) 消失。换入 \(M\) 时，右侧 \(\slashed n\gamma_\beta\slashed n=2n_\beta\slashed n\)，而 \(V^{\alpha\beta}{}_\rho(Kn,-Kn,0)n_\beta=K n^\alpha n_\rho\)。所以 \(\gamma_\alpha\) 的另一侧仍有相邻的两个 \(\slashed n\)。两处 \(M\) 修正均为零。至此可将 (28.3) 乘 \(2J n_\eta,2J n_\lambda\)。该计算同时排除了较低的常数和一次横向阶。

## 28.3　其余收缩

反冲夸克上的两次发射给出 \(2a^\lambda,2a^\nu\)。中心 \(S\) 的有序动量是 \(z(M,-x,-y)\)。提出 \(z\) 后，对其前两个指标收缩 \(n,a\)，记余下的向量为
\[
 C_\tau=(n\cdot a)(2x+y)_\tau
       +a_\tau n\cdot(y-x)-n_\tau a\cdot(x+2y).
 \tag{28.4}
\]
另两个三胶顶点 \(Z,X\) 依次以 \(FZ,XZ,QZ\) 及 \(XZ,GX,SX\) 排序。首项用下列自伴算符表示
\[
 O(c)^\mu{}_\nu=2(\bar a\cdot c)\delta^\mu{}_\nu
         -\bar a^\mu c_\nu-c^\mu\bar a_\nu .
\]
写 \(d_a=a+\bar a\)。电流投影后剩余的硬迹为
\[
 \begin{aligned}
 &(-g_{\mu\nu}+Q_\mu Q_\nu)
 {\rm tr}(\slashed n\gamma^\mu\slashed d_a\gamma_\rho
           \slashed a\gamma_\sigma\slashed d_a\gamma^\nu)
     =4H_{\rho\sigma},\\
 &R_a=2h\,d_a+(B^2-2hB)n,\qquad
 H=R_a\otimes a+a\otimes R_a-(R_a\cdot a)g .
 \end{aligned}
\]
确实，\(-g\) 项由 \(2h\slashed d_a\slashed n\slashed d_a\) 给出，\(QQ\) 项用
\(\slashed Q\slashed n\slashed Q=\slashed Q-\slashed n\) 与 \(Q=d_a+En\) 得到 \(B^2\slashed n\)。这里保留了完整电流投影，单图上不丢弃纵向部分。

令 \(\Phi(C)=\sum_\mu g_{\mu\mu}H(O(n)e_\mu,O(C)e_\mu)\)，\(e_\mu\) 是正交坐标基。把各因子相乘，变体最低可能的分子是
\[
       -128\,z^2\Delta\,J^2u\,(hK^2+EJ)\,\Phi(C).
 \tag{28.5}
\]
第一个 \(z\) 来自 (28.3)，第二个来自 (28.4)。这一收缩用到两切口相同的箭头与度规，切口相位留在软核中。

## 28.4　带一个软动量的矩

固定沿 \(n\) 的总时间 \(t\)，先在软核和两条长度 \(U,V\) 中积分。记无插入的结果为 \(\mathcal M_{d,e}\)，保留第 6 节各行的正弦。尖括号表示插入后除以无插入值的比，均以亚纯延拓理解。以下等式对两行分别成立。

写 \(\mathsf X=tn+Ua,\ \mathsf Y=tn+V\bar a\)，
\(X=\mathsf X^2,\ Y=\mathsf Y^2,\ Z=-(\mathsf X-\mathsf Y)^2\)。
例如 \(x\) 的插入由
\[
 -\tfrac12\partial_{\mathsf X}
       =-\mathsf X\partial_X+(\mathsf X-\mathsf Y)\partial_Z
\]
生成。\(X=tuU,\ Y=tvV,\ Z=BUV\)，所以要先作三个独立标量的导数，再将 \(U,V\) 幂并入 Mellin 指数。令 \(e=d=-2b\)。由 (27.1) 及两行共有的正弦移位负号，
\[
 \frac{\mathcal M_{d-1,e}}{\mathcal M_{d,e}}
       =-\frac{\xi B}{tv},\qquad
 \frac{\mathcal M_{d,e-1}}{\mathcal M_{d,e}}
       =-\frac{\xi B}{tu},\qquad
 \xi=\frac{\alpha(\alpha-b)}{(\gamma-1)(\gamma-b-1)}
       =\frac{\alpha}{2(2+7b)}.
\]
以第一项为例，降低 \(d\) 使第 6 节的 \(\beta\) 增一、\(\gamma\) 减一。对 \(Z\) 求导带来的系数是移位后的 \(-(\gamma-1)\)，不能保留为 \(-\gamma\)。从而
\[
 \begin{aligned}
 t\langle x\rangle &=
    A_0\frac a u + B_0\frac{\bar a}v
           -\frac{\alpha\xi B}{uv}n,\\
 t\langle y\rangle &=
    B_0\frac a u + A_0\frac{\bar a}v
           -\frac{\alpha\xi B}{uv}n,\\
 A_0&=\alpha+(\gamma-1)\xi=\frac{\alpha^2}{2+7b},\qquad
 B_0=-(\gamma-1)\xi=\frac{\alpha(1+3b)}{2+7b}.
 \end{aligned}
 \tag{28.6}
\]
代入 (28.4)，两个向量沿 \(n\) 的共同平移恰好消去，得到
\[
 \begin{aligned}
 t\langle C\rangle
   &=\frac{2A_0+B_0}{2}\left(a-\frac Bv n\right)
      +\frac{2B_0+A_0}{2}\frac uv\bar a,\qquad
       \bar a\cdot\langle C\rangle=0,\\
 t\langle\Phi(C)\rangle
   &=\frac{3u B^2}{8}\left[4h A_0+(2h-B)v B_0\right].
 \end{aligned}
 \tag{28.7}
\]
第二式只需展开 \(O\) 的两因子，用 \(\bar a^2=0\) 以及第一式最后的正交关系。它在对切口求和之前已经成立。

## 28.5　时间、角度和三个能量积分

插入 (28.7) 后，比无分子时多出 \(1/t\)。在变体上，新的时间积分与**原图标量** (27.4) 之比是
\[
 \frac{\displaystyle
  \Delta^{-1}\int_0^\infty d\ell\, e^{-\ell\Delta}
   \int_0^\infty d\ell_H(E\ell+J\ell_H)^{-R-1}}
 {\displaystyle\Gamma(1-R)E^{-R}\Delta^{R-3}}
       =\frac{\Delta}{RJ}.
\]
这里已经包含两种接法的区别，不再乘 \(D_*\)。故相对 (27.5)，除去额外的 \(z^2\) 后，应插入
\[
 -\frac{48}R\,J(hK^2+EJ)\Delta^2 u^2 B^2
                  [4h A_0+(2h-B)v B_0].
\]
角向幂下降 2，余下 \(J,K\) 幂变为 \(E^7[h r^3(1-r)^4+r^4(1-r)^2]\)。记
\[
 \langle i,j\rangle_{x,y}=\frac{(x)_i(y)_j}{(x+y)_{i+j}}.
\]
分别以 \((x,y)=(10b,10b),(-2+12b,7b),(-2-5b,-2-5b)\) 定义 \(J_{ij},E_{ij},U_{ij}\)。两切口共用如下有理函数
\[
 \begin{aligned}
 R_{\rm num}={}&-\frac{48}{R}
       \frac{\mathcal X(c-2)}{\mathcal X(c)}
       \big(h J_{34}+J_{42}\big)\\
    &{}\times
     [4h A_0 E_{72}U_{20}
         +B_0(2h E_{72}-E_{73})U_{21}],\\
 \frac{\mathcal X(c-2)}{\mathcal X(c)}
    & =\frac{9b(1+9b)\,8b(1+8b)}
            {10b(1+10b)\,11b(1+11b)}.
 \end{aligned}
 \tag{28.8}
\]
由升阶乘可得 \(R_{\rm num}=-384b^2/1045+O(b^3)\)，分别有一个 \(b\) 来自共线份额和方括号。乘 (27.2) 便是 (28.1)。独立幂到物理值的匹配按[第 25b 节](25b_lab_matching.md)进行。这里只用首个非零齐次项。更低两阶的开链严格为零，所以壳、反冲和测量的高阶 Taylor 修正不能进入 (28.1)。

## 28.6　检查及其物理含义

* [矩阵与色迹程序](../src/spin_colour.py)用模 \(65537\) 的 Clifford 矩阵，在 \(D=4,6,8\) 各取两组光锥数据，逐个检查 \(\eta,\lambda,\rho\) 的基向量。保留完整开链到 \((\sqrt z)^2\)，共比较 1,584 个矩阵的三个 Taylor 系数。还比较了 116 个硬迹分量以及式 (28.7) 的 12 个向量收缩。高维矩阵的迹除以其矩阵维数，与本文的 \({\rm tr}/4\) 比较。另用显式 SU(2)、SU(3) 矩阵检验 (28.2)。[记录](../results/spin_colour.json)列出实际次数。一般 \(D\) 的论证是前面的代数等式。
* [Gamma 和有理式程序](../src/soft6_gamma.py)对 (27.7)、(28.6)、(28.8) 及首极作精确检查。[结果](../results/soft6_gamma.json)保留了未作 \(b\) 展开的比值。
* [另一条夸克流](28b_fermions.md)用原图和不同的软粒子，检查了不同分子结构。那条流的极点采用自己的约定，不能与 (28.1) 直接相加。

**这排除了什么。** 若企图给每张带有固定标记和独立边幂的前向图分别证明所有 \(m>k\) 的留数和都为零，(28.1) 就是障碍，连把真实 QCD 分子放回来也仍然如此。若要判断真实六阶谱，还须合并恢复物理幂后共振的其他方向、同阶其他图与标记选择，最后才可使用有限性。对物理对数界，甚至不必要求每个额外斜率都消失，只需满足足够多的高阶极点矩约束。
