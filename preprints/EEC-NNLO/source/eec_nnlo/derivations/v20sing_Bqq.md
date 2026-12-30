# 矢量单态盒图的双夸克探测轨道 \(B_{12}(z)\)

本页取 [sbox3](sbox3.md) 的 \(q,\bar q,g,g\) 顺序、Born 归一和 \(dz\)，
剥离 \(a_s^3\kappa\)。由 18 类标量干涉精确消去四个相空间变量，得到最高长度五的迭代积分。第一部分仅需球面上的有理微分，第二部分最后一层允许
\[
                 w^2=\frac{z k(1-k)}{1-z k}.
\]
对 \(0<z<1\) 这是亏格一的曲线。这里没有证明椭圆字母无法进一步消去。输出只替代旧表中重数一的 **Bqq**，不能再叠加旧的 Bqq 数值。两胶子 [既有 GPL](si3gpl.md)、混合 \(4 B_{13}\)、四夸克 F、有限伴随项 [\(G_P\)](v20sing_gpl.md) 和五体仍是不同项。

给定有理开角，入口为 [v20sing_bsolve.py](../src/v20sing_bsolve.py)。程序从 286 和 400 维的稀疏三角方程及内点常数求值，只作一元局域级数运算。相空间求积仅用于独立校验。两个例子为
\[
 B_{12}(1/2)\simeq 0.01084419037773431,\qquad
 B_{12}(37/100)\simeq 0.00914157204246068.
\]
这些数值的截断误差没有严格包络。区分收敛测试和算术半径的具体依据见末节。

## 一、固定胶子总动量后的方位平均

记 \(x=2E_1,\ y=2E_2,\ v=s_{12}=zxy,\ e=s_{34}=1-x-y+v\)。
换成
\[
 x=tX,\quad y=tY,\quad q=zXY=X+Y-1,\quad
 Y=\frac{1-X}{1-zX},\quad 0<t,X<1 .
\]
则 \(v=t^2q,\ e=(1-t)(1-tq)\)。
用 \(X\) 作最后的积分变量时，测度含 \(t(1-q)(xy)^2/[2(1-zX)]\)。
令 \(a=s_{13},b=s_{14},c=s_{23},d=s_{24}\)，
\[
 A=x-v,\quad B=y-v,\quad s=x+y,\quad
 h=v+a+c=tu,\quad j=v+b+d=s-h,\quad L=t(1-q).
\]
两个 Gram 因子为 \(D=L^2,\ H=t^2(u-q)(1-u)\)。在 34 静止系，3 的方向 \(\mathbf n\) 为均匀球面，\(h\) 沿一根固定轴线性变化，故 \(u\) 在 \([q,1]\) 均匀。固定 \(u\) 后，18 类标量函数都与方位角无关，且
\[
 b=A-a,\quad c=h-v-a,\quad d=y-h+a,\qquad
 a=\mu+\rho\cos\phi,
\]
\[
 M=A(A+B)-2ve,\quad
 \mu=\frac{AD-(s-2h)M}{2D},\qquad
 \rho^2=\frac{[D-(s-2h)^2]\,(A^2D-M^2)}{4D^2}.
\]

每项的唯一方位分母是 \(abcd\)。对它长除得到至多二次的商和四个简单分式
\(P(a)+r_a/a+r_b/b+r_c/c+r_d/d\)。用
\(\langle a\rangle=\mu,\ \langle a^2\rangle=\mu^2+\rho^2/2\)。对 \(a\) 定义
\[
 W=\frac{q(1-tY)}{X-tq},\quad
 T_a=\frac{L r_a}{A(h-v)-ve},\qquad
 \langle r_a/a\rangle=\operatorname{sgn}(u-W)T_a .
\]
这是 \(1/(\mu+\rho\cos\phi)\) 的圆周平均。分母里的 \(A(h-v)-ve=tA(u-W)\) 整除 \(a=0\) 时的分子。对 \(b,c,d\) 分别作 \(u\leftrightarrow 1+q-u\)、\(X\leftrightarrow Y\)、两者兼施，四处整除逐个标量系数用有理多项式验证。注意 \(T_b,T_d\) 取 \(j\) 方向的正定义，其符号基准与 \(u\) 方向相反。

先把四个符号都取正，得到 \(P_{\rm av}+\sum_i T_i=K_0\)。两个可能落入区间的极点 \(u=X,Y\) 在 \(K_0\) 中精确抵消。再对 \(u<W\) 补回 \(-2T_a\)，此时 \(q<W<Y\)，另一极点 \(u=Y\) 不进入积分。其余三项由交换得到。二胶子交换和二夸克交换作用在全积分上都保测度。因此全轨道可写成
\[
 B_{12}=\int_0^1dX\int_0^1dt\,
 \frac{t(xy)^2}{2(1-zX)}
 \left[\int_q^1K_0\,du-8\int_q^W T_a\,du\right].
\]
在固定 \(X\) 校验角平均时需改用 \(-4\) 倍两种夸克方向之和。这里和下文 \(K_0,T_a\) 包含标量函数及余下有理分母。生成器 [v20sing_bphi.py](../src/v20sing_bphi.py) 同时检验两种交换。

## 二、极角变量的有限 GPL

定义
\[
 l_h=\log h,\quad l_j=\log j,\quad V=\log v,\quad M_e=\log e,\quad
 A_0=\log(tq),\quad B_0=\log t,\quad Z_0=A_0 B_0,
\]
\[
 C=\operatorname{Li}_2(t)-\operatorname{Li}_2(tq)
    +\tfrac12 V\log\frac{1-t}{1-tq}.
\]
三质量三角是 \(I=-2C/L\)，可由 BDK 给出的三角式用反演和反射恒等式化得。把 hard box 中显式乘 \(I\) 的项并入其有理系数，留下 \(R,S\)，分别指 \(h,j\) 方向。easy box 记作 \(E\)。在 \(u=q\)，
\[
 (l_h,l_j,R,S,E)=(A_0,B_0,C,-C,Z_0).
\]
设 \(\omega_p=du/(u-p)\)，并写 \(\bar p=1+q-p\)，则
\[
 dR=(V-l_h)\omega_{tq}-l_h\omega_{1/t}
       +(l_h-V+M_e)\omega_0 ,
\]
\[
 dE=(V-l_h)\omega_{tq}-l_h\omega_{1/t}
     +(V-l_j)\omega_{\overline{tq}}-l_j\omega_{\overline{1/t}}
     +(l_h+l_j-V)(\omega_q+\omega_1).
\]
对 \(R\) 交换 \(h,j\) 及全部字母的横线即 \(dS\)。另有
\(dl_h=\omega_0,\ dl_j=\omega_{1+q}\)。
这给出内层至多权二的函数。对前置有理系数作部分分式，高阶极点分部积分，简单极点向词首添一字母。把 \(u=q+(U-q)\xi\) 代入，\(U=1,W\)，所有词为 \(G((p_i-q)/(U-q);1)\)。两组分别留下 55、73 个非零系数，最高权三。

[v20sing_bu.py](../src/v20sing_bu.py) 生成部分分式，[v20sing_bword.py](../src/v20sing_bword.py) 逐组验证两端 \((u-u_*)^{-4},\ldots,(u-u_*)^{-1}\) 的系数全为零。做这个检验时把 \(A_0,B_0,M_e,C,Z_0,1\) 当成形式独立的元素。端点分部积分取共同的有限部，高阶极点要保留被乘函数泰勒展开的对应系数，不能仅把发散端点原函数替换成零。此处出现的高阶极点只乘解析芽。

## 三、把缩放能量 \(t\) 的积分变成一阶微分系统

把第二节的各项及其导数递归所需的低权项排成 \(b_i\)，包括内点常数。两组分别有 71 和 94 项。移动 GPL 的全微分从词中每次删一字母，乘与前后邻点差之比的 \(d\log\)。固定端点为 1 和 0，相等字母的零差按共同切向基点取常数。另有
\[
 dC=\tfrac12\left((A_0+B_0)\,d\log\frac{1-t}{1-tq}+M_e\,d\log q\right).
\]
于是 \(db_i=\sum c_{ijg} b_j d\log g\)，其中 \(g\) 是 \(t,X,q\) 的有理多项式。这里暂以 \(X,q\) 为独立变量，将 \(Y=1+q-X\) 代入。缩放能量的有理分母和微分字母在 \(t\) 上最高二次。出现的两项为
\[
 F_1=-qY t^2+2qt-X,\qquad F_2=q^2t^2-2Xqt+Xq+X-q.
\]
它们的判别式
\[
 \Delta_1=4q(q-XY),\qquad
 \Delta_2=4q^2(q-XY)
\]
在 \(q=zXY\) 下分别与 \(q^2,q^3\) 成正比。

* [v20sing_bfiber.py](../src/v20sing_bfiber.py) 在 \(\mathbb Q(X,q)\) 上分解每个 \(t\) 有理权。一次极点通常展开，二次项在商环中取线性余式，得到 \(F_t/F\) 和 \(1/F\) 两个系数。程序逐式验算回代恒等式。
* [v20sing_bhermite.py](../src/v20sing_bhermite.py) 把高阶极点和多项式分部积分，每做一次都把微分转给低一权的 \(b_j\)。边界 \(b_i^0,b_i^1\) 取 \(\log t,\log(1-t)\) 的有限部。高阶极点所需的边界泰勒系数由微分方程的幂和对数递推得到。
* 最后只用两端的 \(b_i^\sigma\) 与
  \[
     U_i[\omega]=\operatorname{FP}\int_0^1 b_i\,\omega_t\,dt .
  \]
  对一次和二次因子都可取 \(\omega=d\log F\)，二次因子还可取
  \[
    \omega=\frac{1}{\sqrt{\Delta}}d\log
      \frac{2a t+b-\sqrt{\Delta}}{2a t+b+\sqrt{\Delta}},
    \qquad F=a t^2+b t+c .
  \]
  后式的 \(dt\) 分量是 \(1/F\)，而 \(\omega_X\) 为有理式。
  \(\partial_X\omega_t-\partial_t\omega_X=\lambda\omega_t\)，对数微分时 \(\lambda=0\)，第二种二次核时 \(\lambda=-\Delta_X/(2\Delta)\)。

令 \(k=X,\ q=z k(1-k)/(1-zk)\)，这里的 \(\partial_k\) 包含 \(q\) 的变化。逐项求导后
\[
 \partial_k U_i[\omega]=
 [b_i\,\omega_k]_0^1+\lambda U_i[\omega]
 +\sum_{j,g}c_{ijg}\operatorname{FP}\int_0^1 b_j
 \frac{\omega_t\,g_k-\omega_k\,g_t}{g}\,dt.
\]
楔积项只含简单极点，回到同一组 \(U\)，后一项权数严格下降。边界项由 \(b_i^\sigma\) 给出。为对接先以 \(Y\) 作外变量的旧表，代码初始测度取 \(t(xy)^2/[2(1-zY)]\)，[v20sing_bfiberk.py](../src/v20sing_bfiberk.py) 最后乘 \(|dY/dk|=(1-z)/(1-zk)^2\)，即第一节的测度。

两套精确表 [bk0](../results/v20sing_bk0.json.gz) 和 [bk1](../results/v20sing_bk1.json.gz) 分别有 286、400 个状态和 801、1235 个微分连接。字段 matrix[i] 每个 \([j,r]\) 表示矩阵元取 pool[r]，weights 是最后要积分的有理行。最终文件内的多项式每个单项为 \([[0,i,j,0],c]\)，表示 \(c k^i z^j\)。三种状态的自连接为 \(-d\log q\)，另三种为 \(-3d\log q/2\)。对应状态乘上 \(q\) 或 \(q^{3/2}\) 后系统严格降权，末层字母全在 \(\mathbb Q(k,z,\sqrt q)\)。选择实开区间上 \(\sqrt q>0\)。初始值来自固定内点的 GPL 及一次 \(t\) 积分，权至多四，最后一层因而至多五。

## 四、最后一层的高阶极点和椭圆字母

[v20sing_bkhermite.py](../src/v20sing_bkhermite.py) 只将两种二次核 \(1/F\) 对应的状态乘 \(q\)，把剩余对角项写为
\(-\epsilon_i d\log q/2\)，其中 \(\epsilon_i=1\) 仅用于 \(F_2\) 对应的 \(1/F_2\)。这样每个非对角系数仍是有理真分式，且没有重复极点。在有理 \(z\) 上，设 \(D L\) 为所有分母和 \(\operatorname{num}(q)\operatorname{den}(q)\) 的最小公倍数，\(D\) 无重根，\(L\) 为其余重数。最终行 \(N_i/(DL)\) 通过
\[
 N_i=D P_i'-
    \left(D L'/L+\epsilon_i D q'/(2q)\right)P_i
       +L S_i
\]
拆成有理边界 \(P_i/L\) 和简单分式 \(S_i/D\)，非对角部分乘 \(P_i/L\) 向低权状态回填。对于 \(\epsilon_i=0\) 固定 \(P_i\) 的 \(\deg L\) 次项为零，\(\deg S_i<\deg D\)。对于 \(\epsilon_i=1\) 不限制上述系数，改取 \(\deg S_i<\deg D-1\)。齐次方程中有限点的极点计数迫使 \(P_i/L\) 无有限极点，因为对数导数的非零留数均为半整数，无法抵消非零整数的极点阶。无穷远处的次数和上述规范再令剩余多项式为零。矩阵为方阵，这也给出任意一般开角上的有限约化算法。

[精确检验](../results/v20sing_Bqq_hermite.json) 在 \(z=1/2\) 分别用 25、39 阶矩阵，在 \(37/100\) 用 25、41 阶。全部方程都以有理数回代。第二组各有两个 \(\epsilon_i=1\) 的非零简单分式余项，状态号 274 与 285，从零开始计数。在这一基底中两项保留椭圆字母。这里的检验不能排除再用跨状态恒等式消去它们。

## 五、复现和交叉检查

项目根目录中沿用 \(\mathrm{PYTHONPATH}=\texttt{build/lib;src}\)，用 Python 3.12 和 python-flint。已有数据表时直接运行

    python src/v20sing_bsolve.py 1 2 74 107 -1
    python src/v20sing_bsolve.py 37 100 59 91 1
    python tests/v20sing_bqq.py

依次给出角度分子、分母、局部级数截断阶、十进制工作精度和绕过表观碰撞的半平面。也可调用 v20sing_bsolve.stripped_Bqq("1/2")。重生成时按 bphi → bu → bword → bfiber → bhermite → bfiberk → bkhermite 依次执行 src/v20sing_*.py。bkhermite 用于独立检验最终约化，求值器直接使用约化前的有理行。

[v20sing_banchor.py](../src/v20sing_banchor.py) 先在内部 \(t\) 点直接求第二节的 GPL，再在两个方向以 Taylor 和 Frobenius 级数连续至 \(0,1\)。端点坐标 \(\tau=(t-a)/d\) 下常数用 \(\log \tau=\log|t-a|-\log|d|\) 平移到规定的有限部。最后对 \(k\) 做类似积分，靠近端点令 \(k=a+d\tau^2\)，去掉 \(\sqrt q\) 所致半次幂。正则点用距离最近极点的一部分作步长。端点每个 \(\tau^j\log^p\tau\) 用 \((-1)^p p!/(j+1)^{p+1}\) 的矩。所有负次幂在物理和中应相消，程序记录其残差。中途绕过的实字母碰撞是部分分式产生的表观奇点，原来的两端正实积分在内点解析。若实数距离过小使双精度无从定位路径，路径算法需要更高精度的选点。

* [独立检验](../results/v20sing_Bqq_checks.json) 的五个方位平均，以原始旋量核的 240 个等距方位角为对照，最大 \(|\delta|/(1+|K|)\) 为 \(4.58\times10^{-14}\)。三个完整球面用另一套八扇区旋量积分，最大缩放差 \(4.04\times10^{-11}\)。两个最终系统在 \(k=2/5,z=1/2\) 直接重算 \(k\pm10^{-9}\) 的初值并取中心差分，逐行导数的最大缩放差 \(9.46\times10^{-18}\)。
* \(z=1/2\) 时，[43 阶上半平面](../results/v20sing_Bqq_1_2_43_1.json) 与 [74 阶下半平面](../results/v20sing_Bqq_1_2_74_-1.json) 的实部相差 \(4.14\times10^{-13}\)，后者虚部 \(7.60\times10^{-25}\)，端点负幂系数的最大残差 \(2.01\times10^{-23}\)。
* [\(z=37/100\) 的 59 阶值](../results/v20sing_Bqq_37_100_59_1.json) 虚部绝对值低于 \(4\times10^{-18}\)。[旧四维直接积分](../results/v20sing_quad.json) 的 12 阶结果在上述两角分别为 0.01084814 和 0.00914670，与解析结果的偏差小于 \(5.2\times10^{-6}\)。旧网格只核查整体符号和量级。独立测试 Python 接口得到 [\(B_{12}(3/4)\simeq 0.0163658327146003\)](../results/v20sing_Bqq_3_4_api.json)。
* 返回值里的 +/- 只传播截断后运算的舍入半径，不是无限级数的误差限。精确部分是代数约化和有限迭代积分定义。

## 六、混合探测与其他切口为何不能直接套用

若改测 \(1,3\)，取 \(s_{13}=g=zxy,\ s_{24}=m=1-x-y+g\)，此时 \(v=s_{12},e=s_{34}\) 都随方向变化。令 \(v=\alpha\beta,\ e=(1-\alpha)(1-\beta),\ \alpha\ge\beta\)，三角根变成 \(\alpha-\beta\)，\(H=(\alpha-1+y)(1-y-\beta)\)。余下相空间含
\[
 R=4gm\,b c-(gm+b c-ve)^2,\quad
 b=x-g-v,\quad c=y-g-e,
\]
其关于 \(\beta\) 的判别式为
\[
 16gm(xy-g)\,\alpha(\alpha-x)(1-\alpha)(\alpha-1+y).
\]
一般 \(\alpha\) 上涉及四个不同支点，第一节的有理方位平均不能原样使用。[混合盒图](v20sing_mix.md) 改为固定两对不变质量，将其降为二维，后续 [完整盒图](v20sing_box.md) 给出混合项可直接求和的表示。四夸克 F 除这种三角依赖还有 \(h_{14},h_{12},h_{34}\) 和不同盒参量，五体则在 [径向积分](v20sing.md) 后仍有六个连续变量。本页没有把这些余项计入 \(B_{12}\)。

