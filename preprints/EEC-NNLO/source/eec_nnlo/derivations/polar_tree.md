# 矢量流到三个无质量部分子的极化能量关联

以下在衰变粒子的静止系取 \(Q^2=1\)。此处只包含一个矢量流与一条初级费米线，
可用于与外部极化密度矩阵收缩。若将该流嵌入有色母粒子的衰变，应另核对强顶点的色序及非阿贝尔辐射。
该核本身不能代表五体末态的所有干涉。
[代码](../src/polar_tree.py) 和 [验证](../tests/test_polar_tree.py) 均由树级迹推导。

## 主结果

两个单位方向为 \(n,m\)，
\(w=(1-n\cdot m)/2,\ v=1-w\)。测度为
\(d\Omega_n d\Omega_m/(4\pi)^2\)。固定 \(n\) 时第二个方向的测度为
\(dw\,d\phi/(2\pi)\)。
每个有序对给出 \(x_i x_j/4\)。对任意极化密度矩阵 \(\rho\)，
\(\operatorname{tr}\rho=1\)，结果按 \(\rho_{ab}T^{ba}\) 收缩。
记 \(G(n)=\tfrac32(I-nn^{\mathsf T})\)。二体不同腿贡献为
\(G(n)\delta(1-w)/2\)，自关联为 \(G(n)\delta(w)/2\)。

在 \(0<w<1\)，去掉 \(aC_F\)，取正交基

\[
 e_+=\frac{n+m}{2\sqrt v},\quad
 e_-=\frac{n-m}{2\sqrt w},\quad
 e_\perp=\frac{n\times m}{2\sqrt{wv}},\qquad P_i=e_i e_i^{\mathsf T}.
\]

令 \(A_0=A/C_F\)，其具体形式及唯一需要另算的 \(R\) 为

\[
 A_0=\frac{3-2w}{2vw^5}
    \left[3w(2-3w)+2(2w^2-6w+3)\ln v\right],\quad
 R=\frac{2}{w^4}\left[w(6-5w)+2v(3-w)\ln v\right].
\]

则

\[
 \boxed{T=\tfrac32\left[pP_++dP_-+A_0P_\perp\right]},
 \qquad p=wA_0-R,\quad d=vA_0+R .
\]

其中 \(p+d=A_0\)，故 \(I/3\) 收缩给出已知的 \(A_0(w)\)。
将全部增强项与有界项分开，有等价表达式

\[
 T=A_0\frac{G(n)+G(m)}{2}+\tfrac32 R(P_--P_+).
\]

第二项两个端点均有界，但极限中的方位角依赖应保留。
`eigen(w)` 返回实际本征值 \(3(p,d,A_0)/2\)，`AR(w)` 返回 \((A_0,R)\)。

## 一、树级 Dirac 迹及相空间归一化

记三体 \(p_1,p_2,p_3\) 分别为夸克、反夸克、胶子。\(q=\sum_i p_i\)，
\(B=1-x_2,\ C=1-x_1,\ S=s_{12}=1-B-C\)。
剥离耦合和色矩阵的辐射顶点为

\[
 V^{\alpha\mu}=\frac{\gamma^\alpha[\gamma\cdot(q-p_2)]\gamma^\mu}{B}
   -\frac{\gamma^\mu[\gamma\cdot(q-p_1)]\gamma^\alpha}{C}.
\]

与任意 \(q\cdot e=0\) 的实矢量收缩，记 \(u_i=p_i\cdot e,\ \xi=-e^2\)，
\(V^\alpha=V^{\alpha\mu}e_\mu\)，
\(\bar V^\alpha=\gamma^0(V^\alpha)^\dagger\gamma^0\)。
对胶子作物理极化和，借助 Ward 恒等式可用 \(-g_{\alpha\beta}\)。
迹 \(-\mathrm{tr}[(\gamma\cdot p_1)V^\alpha(\gamma\cdot p_2)\bar V_\alpha]\)
的两个自乘分子和单个交叉分子（已计相对负号）为

\[
 \begin{aligned}
 N_B&=4\xi BC-16 B u_2(u_1+u_2),\\
 N_C&=4\xi BC-16 C u_1(u_1+u_2),\\
 N_\times&=4\xi S-8\left[(1-B)u_1^2+(1-C)u_2^2-(B+C)u_1u_2\right].
 \end{aligned}
\]

相加后
\[
 \frac{N_B}{B^2}+\frac{N_C}{C^2}+\frac{2N_\times}{BC}
 =\frac4{BC}\left[\xi(x_1^2+x_2^2)-4(u_1^2+u_2^2)\right].
\]
Born 二体的静止系空间自旋和为 \(2(I-nn^{\mathsf T})\)，未极化收缩为 \(4/3\)。
三体强耦合和相空间比在提出 \(a C_F\) 后为 \(8\pi^2/(16\pi^2)=1/2\)
乘 \(dx_1dx_2\) 与归一化整体旋转测度。由此三体张量为

\[
 H^{ab}=\frac{3}{2BC}\sum_{i=1}^2 x_i^2
       (\delta^{ab}-n_i^a n_i^b).
\]

无极化极限立刻还原 \((x_1^2+x_2^2)/(BC)\)。代码用八个 Dirac 矩阵的配对递推逐项核对三个分子，
另以复矩阵在具体运动学直接收缩，未以无极化结果拟合自旋项。

## 二、固定探测器的角度积分

令实测两腿能量分数为 \(x,y\)，未测腿为 \(h=2-x-y\)。
\(h n_h=-xn-ym\)，
\(s_{nm}=1-h=wxy\)。
固定 \(n,m\) 后由测量 delta 得
\(0<x<1,\ y=(1-x)/(1-wx)\)。
因归一化的整体旋转测度分解为 \(d\Omega_n/(4\pi)\) 与
\(d\phi/(2\pi)\)，将能量权、测量 Jacobian 和 \(dy\) 一并处理后得

\[
 J(x,w)=\frac{(xy)^2}{2(1-wx)}.
\]

具体地，\(\delta(w-w_{nm})=xy\delta(1-x-y+wxy)\)。
原有六种有序指派，夸克反夸克互换不改变 \(H\)，可化为胶子分别在三个位置上各一次，加权 \(xy/2\)。
三项通分时设 \(D=(1-x)(1-y)(1-h)=wv x^2y^2\)。
实测第一腿的两个费米子指派给
\(x^2[(1-y)+(1-h)]/D=x^3/D\)，另两腿同理。故

\[
 T=\frac32\int_0^1\frac{dx}{2wv(1-wx)}
 \left[(x^3+y^3+h^3)I-x^3nn^{\mathsf T}-y^3mm^{\mathsf T}
       -h(xn+ym)(xn+ym)^{\mathsf T}\right].
\]

混合 \(e_+,e_-\) 分量在 \(x\leftrightarrow y\) 时变号。
换元是对合，保持 \(dx/(1-wx)\) 的绝对值。
法向分量给 \(3A_0/2\)。投影到角平分线及差向量方向，
利用 \(x^3+y^3+h(x+y)^2=x^3+y^3+h^3+4whxy\)，
\(x^3+y^3+h(x-y)^2=x^3+y^3+h^3-4vhxy\)，得到主结果，其中

\[
 A_0=\int_0^1\frac{x^3+y^3+h^3}{2wv(1-wx)}dx,\quad
 R=\int_0^1\frac{2hxy}{1-wx}dx
 =4\int_0^1\frac{x(1-x)^2}{(1-wx)^2}dx .
\]

最后一步写 \(h=(1-x)+(1-y)\)，利用同一对合。
令 \(u=1-wx\) 后按 \(u\) 的整数幂在 \(v\le u\le1\) 逐项积分，
只有 \(u^{-1}\) 给出 \(-\ln v\)。脚本在有理函数域中完成并验证这一步。

## 三、稳定求值和两个端点

小角时用两个收敛级数

\[
 d=\sum_{k=-1}^{\infty}\frac{k^2+15k+32}{(k+3)(k+4)(k+5)}w^k,\qquad
 R=\sum_{k=0}^{\infty}\frac{8(k+1)}{(k+2)(k+3)(k+4)}w^k .
\]

由 \(A_0=(d-R)/v\) 和 \(p=wA_0-R\) 恢复其余分量。代码在 \(w<1/4\) 下采用 Horner 求和。
截断到 \(k=N\ge0\) 后两个级数的误差均小于 \(w^{N+1}/(1-w)\)，因所有系数小于 1。前几项为

\[
 \begin{aligned}
 p&=\frac5{12}+\frac{41}{60}w+\frac{53}{60}w^2+O(w^3),\\
 d&=\frac3{4w}+\frac8{15}+\frac25 w+\frac{11}{35}w^2+O(w^3),\\
 R&=\frac13+\frac4{15}w+\frac15w^2+O(w^3).
 \end{aligned}
\]

背对背时令 \(L=\ln v\)，有

\[
 \begin{aligned}
 p&=\frac{-L-3/2}{v}-5-4L+v(-12L-23/2)+v^2(-28L-21)+O(v^3|L|),\\
 d&=\frac12-L+v(3L+23/2)+v^2(27L+42)+O(v^3|L|),\\
 R&=2+v(8L+16)+v^2(36L+42)+O(v^3|L|).
 \end{aligned}
\]

两端均有 \(A_0=p+d\)。
`eigen(v,side=1)` 和 `AR(v,side=1)` 可直接给正距离，避免从极接近 1 的有限精度 \(w\) 恢复小差。
代码在此使用闭式
\(d=[9w-15w^2/2-w^3+(9-12w+2w^2)L]/w^5\)；
\(A_0=(d-R)/v\)。
[报告](../results/polar_tree.json) 给出更高阶系数。

## 四、固定一个方向的能量矩

单探测器二体项为 \(G(n)\)。定义一阶单能流张量 \(S^{(1)}(n)\)，同样提出 \(aC_F\)。
其纵向投影从三体计算，不受两体虚图影响。令 \(x_i\) 为被测腿的能量分数，
则 \(\sin^2\chi_{ij}=4s_{12}s_{13}s_{23}/(x_i^2x_j^2)\)。
把 \(H\) 与 \(n_i n_i^{\mathsf T}\) 收缩并乘 \(x_i/2\)，费米子给 \(3S/x_i\)，胶子给 \(6S/x_3\)。
固定 \(x_1=x\) 时积分 \(x_2\) 从 \(1-x\) 到 1，\(S=x+x_2-1\)；
固定 \(x_3=x\) 时 \(S=1-x\)，另一变量的积分宽度为 \(x\)。
因此各腿对纵向谱的贡献为

\[
 L_q(x)=L_{\bar q}(x)=\frac32x,\qquad L_g(x)=6(1-x).
\]

相加积分给 \(9/2\)。按三个极化态平均，纵向截面为
\(\sigma_L/\sigma_0=(3/2)a C_F+O(a^2)\)。
包含两体虚图时，\(\operatorname{tr}S^{(1)}/3=3/2\) 由总率给出，
故 \(S^{(1)}(n)=(9/2)nn^{\mathsf T}\)。
归一至包含修正的宽度时另减 \((3/2)G(n)\)。

逐事例对第二条腿有
\(\sum_j x_j w_{ij}/2=1/2\)，直接来自 \(\sum E_j=Q\) 和 \(\sum\mathbf p_j=0\)。
于是对闭区间张量的 \(w\) 矩

\[
 \int\frac{d\Omega_m}{4\pi}w T^{(1)}(n,m)
 =\frac94 nn^{\mathsf T}
 \quad\text{（Born 分母）},\qquad
 =\frac94 D_n
 \quad\text{（含修正的宽度作分母）},
 \qquad D_n=\frac{3nn^{\mathsf T}-I}{2}.
\]

另可完全独立地用全角张量核算此矩。取
\(m=(1-2w)n+2\sqrt{wv}\,t\)，这里 \(t\) 是单位切向量。
令 \(L_n=n^{\mathsf T}Tn\)。有

\[
 \begin{aligned}
 T&=A_0G(n)+L_n(nn^{\mathsf T}-tt^{\mathsf T})
                  +M(nt^{\mathsf T}+tn^{\mathsf T}),\\
 M&=\tfrac32\sqrt{wv}\,(p-d),\\
 L_n&=\frac{3}{2w^4}\left[-2w^3-5w^2+6w+(6-8w)\ln v\right]
 =\sum_{k\ge0}\frac{3(k+7)}{(k+3)(k+4)}w^k.
 \end{aligned}
\]

从而 \(\langle T-A_0G(n)\rangle_\phi=L_n D_n\)，
\(\int_0^1 L_n dw=7/2\)，
\(\int_0^1 w L_n dw=9/4\)。
后一式的级数项是
\(F_k-F_{k+1}\)，\(F_k=15/[2(k+2)]-9/[2(k+3)]\)。
另一个独立核验为横向动量守恒
\(\int_0^1\sqrt{wv}M\,dw=0\)。用 \(d,R\) 的级数，去掉 \(3/2\) 后
\(k=-1\) 项积分为零，其余各项的望远镜原函数是
\(-11/(k+2)+18/(k+3)-6/(k+4)+4/(k+2)^2\)。
符号脚本验证三条恒等式并作数值积分。

## 五、闭区间局部减除

对固定 \(n\) 的光滑权重 \(W=W(n,m)\)，记 \(W_0=W(n,n),W_1=W(n,-n)\)。
令 \(\eta=1\) 表示 Born 分母，\(\eta=0\) 表示含修正的宽度作分母。
由对称性，端点张量只有 \(I\) 与 \(nn^{\mathsf T}\)。
标量端点的系数可由零次和一次矩固定。
背端纵向项不存在，因两体虚图沿腿方向没有投影，且 \(L_n\) 在此可积。
前端纵向自关联把单探测器谱另乘 \(x/2\)，
\(\sum_i\int_0^1 x L_i(x)dx/2=1\)。
非对角的 \(L_n\) 在 \(w=0\) 亦可积。
因此可用如下对两个端点同时减除的等价分布处方

\[
 \boxed{\begin{aligned}
 \int\frac{d\Omega_m}{4\pi}\,T^{(1)}W
 &=\int_0^1dw\int_0^{2\pi}\frac{d\phi}{2\pi}
 \left\{T W-A_0(w)G(n)[(1-w)W_0+w W_1]\right\}\\
 &\quad+D_n W_0+\eta\frac34G(n)(W_0+W_1).
 \end{aligned}}
\]

其中 \(T\) 是未加接触项的实核。上式的端点系数属于所写的双端处方，
改为仅对端点领先幂取 plus 时系数随处方改变。
\(TW-A_0G(n)[vW_0+wW_1]\) 中最强的奇性为
\(O(w^{-1/2})\) 或 \(O(v^{-1/2}|\ln v|)\)，可局部积分。
这也适用于先对外层测量分布作光滑测试的 boost 问题。
若直接切角度 delta，需要先做相应变量换元与 Jacobian。

`fixed_axis(w)` 给 \((A_0,L_n,M)\)，
`local(w,W,W0,W1)` 给积分内大括号在 \((n,t,n\times t)\) 基中的矩阵。
切向量随方位角旋转，积分前须转到公共基。
`contacts(W0,W1,normalized=True)` 返回末行张量在
\((I-nn^{\mathsf T},nn^{\mathsf T})\) 上的两个系数。
`normalized=False` 采用 Born 分母。

## 复算

```bash
OPENBLAS_NUM_THREADS=1 python tests/test_polar_tree.py --report
```

九个指定角度各取 128 个 Gauss–Legendre 能量点，对胶子所在的三种位置
分别用 \(4\times4\) Dirac 矩阵收缩，再积分整个空间张量。
最大本征值相对差 \(8.91\times10^{-14}\) 以下，
非对角元最大绝对值 \(3.58\times10^{-12}\) 以下。
矢量流及胶子的 Ward 缩并相对范数均小于 \(2.87\times10^{-16}\)。
量纲均按 \(Q=1\)。测试另在两个端点距离 \(10^{-28}\) 处核对
\(\operatorname{tr}T/3=A_0\)，并对比两个空间基及局部减除。
这些为代数与数值自检，未独立重算所引用的包容总宽度修正。
