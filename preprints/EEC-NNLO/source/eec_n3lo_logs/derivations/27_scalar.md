# 27　两条测量腿都软时，两个切口的斜率 11 留数之和

[第 26 节](26_double_soft.md)按独立边幂找到了恰好两个切口。以下给出这两个切口的**标量**首项。先按独立幂识别指定射线，再把该系数延拓到单位边幂、标准测量权。这一顺序记为“指定分支”。在一般 \(b\) 下，两图的指定分支都不为零。分子和颜色见[第 28 节](28_spin_colour.md)。

## 27.1　约定与答案

取 \(Q_{\rm tot}^2=1\)，\(D=4+2b,\ h=1+b\)。为避免和顶点名、维数参数混淆，记两条硬反冲腿为 \(a,\bar a\)，其不变量为 \(B\)。以 \(n^2=0,\ 2Q_{\rm tot}\cdot n=1\) 的 \(n\) 沿共线方向。定义
\[
 \begin{gathered}
 J=Er,\qquad K=E(1-r),\qquad
 a+\bar a=Q_{\rm tot}-E n,\qquad B=2a\cdot\bar a=1-E,\\
 u=2n\cdot a,\qquad v=2n\cdot\bar a=1-u,\qquad
 0<E,r,u<1,\\
 p=1+2b,\quad d=-2b,\quad \alpha=1+4b,\quad
 \gamma=-1-6b,\quad R=2\alpha,\quad c=3-R=1-8b .
 \end{gathered}
\]
这里 \(B\) 不表示 Beta 函数。设
\[
 \begin{aligned}
 G&=\frac{\Gamma(b)}{\pi}\,
       \Gamma(\alpha)^2\Gamma(\alpha-b)^2
       \Gamma(\gamma)\Gamma(\gamma-b),\\
 \mathcal X(c)&=
 \frac{\Gamma(h-1)^2\Gamma(h-c)\Gamma(2+c-2h)}
      {\Gamma(c)\Gamma(3h-2-c)},\\
 \mathcal F&=\Gamma(p)^2G\,\Gamma(1-R)\,\mathcal X(c)\,
   \mathrm B(10b,10b)\,\mathrm B(-2+12b,7b)\,
   \mathrm B(-2-5b,-2-5b).
 \end{aligned}
 \tag{27.1}
\]

以下系数采用去掉公共常数的积分规范。软积分按[第 6 节](06_cuts.md)的表去掉公共相位与 \((4\pi)^{-D}\)，保留各切口的相对相位。共线横向测度取 \(d^{2h}\mathbf v\,d^{2h}\mathbf w/\pi^{2h}\)，两体反冲测度取 \(B^b(uv)^b du\)。其余壳的纯常数、方向面积、整体顶点因子、耦合与截面归一化都取出。此约定只为比较分支，非物理截面系数。

| 图 | \(LRR\) 除以 \(z^{-1+11b}\) | \(RRR\) 除以 \(z^{-1+11b}\) |
|---|---|---|
| 原图 | \(\mathcal F\sin\pi(\gamma-b)\) | \(-\mathcal F e^{i\pi b}\sin\pi\gamma\) |
| 变体 | 同列原图乘 \(D_*\) | 同列原图乘 \(D_*\) |

其中
\[
 D_*=-\frac{\mathrm B(10b-1,10b)}{\mathrm B(10b,10b)}
      =-\frac{20b-1}{10b-1}.
\]
原图的和为
\[
 \boxed{\displaystyle
 \mathcal F e^{-6 i\pi b}\sin\pi b
 =-\frac{209}{529200\,b^8}+O(b^{-7}).}
 \tag{27.2}
\]
单独的 \(LRR\) 首极是此数的 7 倍。取实部或加共轭图不会消掉这一实数首极。这里已按上面约定去掉公共相位。若改用其他切割约定，须连同公因子一并变换。

## 27.2　从齐次动量到三个 Beta 积分

两条测量腿的能量分数为 \(zf_1,zf_2\)，角平面上取它们的方向为 \(0,\mathbf e\)，其中 \(\mathbf e^2=1\)。交换两个方向并反射横平面可回到[第 25b 节](25b_lab_matching.md)的坐标。两条未测共线腿的方向为 \(\mathbf v,\mathbf w\)，各角坐标的共同小尺度是 \(\sqrt z\)。记
\[
 \Delta=JK|\mathbf v-\mathbf w|^2,\qquad
 s_{j\mathsf k}=z\Delta+O(z^2).
\]
将纯软动量除以 \(z\)，记为 \(x,y,M=x+y\)。按第 26.1 节的路由，在提出各自的 \(z\) 次幂后，保留下表各分母。

| 线 | 首层 |
|---|---|
| \(LF,RG\) | 各为 \(B\) |
| \(LN,RJ\) | \(\Delta+2E n\cdot M,\ \Delta\) |
| \(NH\) | 原图为 \(\Delta\)，变体为 \(2J n\cdot M\) |
| \(HP,e_Q\) | \(f_1J\mathbf v^2,\ f_2K|\mathbf w-\mathbf e|^2\) |
| \(VW,GV\) | \(f_1u,\ f_1u+2a\cdot x\) |
| \(XZ,GX\) | \(f_2v,\ f_2v+2\bar a\cdot y\) |

纯软三条线按第 6 节的 \(LRR,RRR\) 两行计算。\(V\) 和 \(X\) 在两行都在右侧，因此两条支路时间均为正，测量能量的常数位移完全相同。两条实壳与一条实壳加一个右虚圈的相对相位不能略去。前者的软测度与传播子给 \(z^{4h-2}\)，后者给 \(z^{2h+2(h+1)-4}\)，二者相等。加上测量权 \(z^{2(2h+1)}\)、共线壳 \(z^{2h}\)、角测度 \(z^b\) 和表中分母 \(z^{-11}\)，净幂正好是 \(-1+11b\)。

给 \(GV,GX\) 的分母分别引入长度 \(U,V\)。先积 \(f_1\)，除去 \(1/(J\mathbf v^2)\) 后得到
\[
 \int_0^\infty f_1^{2h+1}\frac{e^{-Uf_1u}}{f_1^2u}\,d\log f_1
       =\Gamma(p)\,u^{-1-p}U^{-p}.
\]
第二条腿同理。由于原长度测度是 \(dU\,dV\)，留下的双 Mellin 指数恰为 \(d=1-p\)，**不再**除以 \(\Gamma(d)^2\)。沿 \(n\) 的总时间为 \(t\)，于是两个软核共有
\[
              G\,t^{-R}(uv)^{-\alpha}B^{-\gamma}.
\]
第 6 节的两行给出的正弦之差为
\[
 \sin\pi(\gamma-b)-e^{i\pi b}\sin\pi\gamma
            =-e^{i\pi\gamma}\sin\pi b.
 \tag{27.3}
\]
另外五行在第 26 节的指定分支中不存在。特别是，这里没有第 6 节结尾所用的四项抵消。

原图沿 \(LN\) 的长度为 \(\ell\)，\(t=E\ell\)。母线积分及另外两条共线分母给出
\[
 \frac1{\Delta^2}\int_0^\infty e^{-\ell\Delta}(E\ell)^{-R}\,d\ell
   =\Gamma(1-R)E^{-R}\Delta^{R-3}.
 \tag{27.4}
\]
变体用 \(t=E\ell+J\ell_H\)，保留一条 \(1/\Delta\)。
将 \(\ell_H\) 从 0 积到无穷大后，用
\(\Gamma(2-R)=(1-R)\Gamma(1-R)\)，得到 (27.4) 乘 \(-E/J\)。先在独立母线幂处积分再延拓可以避免把不相交的绝对收敛域混用。另一个检验是对两个分母作部分分式，丢掉纯齐次无尺度项。

横向积分依次应用两点卷积公式，得到
\[
 \int\frac{d^{2h}\mathbf v\,d^{2h}\mathbf w}{\pi^{2h}}\,
 \frac{1}{\mathbf v^2\,|\mathbf v-\mathbf w|^{2c}\,|\mathbf w-\mathbf e|^2}
             =\mathcal X(c).
\]
硬共线壳给 \(J^{2h}K^{2h}d\log J\,d\log K\)。除去 \((JK)^{1+c}\) 后是 \((JK)^{10b}\)。两体反冲在其静系中 \(u=(1-\cos\theta_*)/2\)，给 \(B^b(uv)^bdu\)。所以原图最后的权为
\[
 [r(1-r)]^{10b-1}\,dr\quad
 E^{-3+12b}(1-E)^{-1+7b}\,dE\quad
 (uv)^{-3-5b}\,du.
 \tag{27.5}
\]
变体多出 \(-1/r\)。这就得到 (27.1) 和 \(D_*\)。在[第 25b 节](25b_lab_matching.md)的 Laplace 求法中，两点反冲的横积分给 \(1/\Gamma(h)\)，反演把总尺度的 Gamma 积分变为这里的 \(E\) 积分。反冲规范取出这个 \(1/\Gamma(h)\)。下节从头在参数空间验证这一步。

## 27.3　直接从正参数求原图的全实留数

这里完全不用软壳积分公式。目的是在另一组坐标中检验阶数、端点和归一化。取 (22b.2) 的 \(C=1\) 截面和单位边幂。把沿射线的径向参数记为 \(\varepsilon\)，暂不和 \(z\) 合并。把 \(f_a,f_{\bar a}\) 的极限记为 \(A,\bar A=1-A\)，把 \(f_x,f_y,f_j,f_{\mathsf k}\) 除以 \(\varepsilon\) 后的首项记为 \(x,y,j,k'\)。这些小写字母在本节都是正份额。下述长度也均指乘上 \(\varepsilon^{d_e}\) 后的首项。

| 边 | 长度 |
|---|---|
| \(LN,NH,RJ\) | \(\ell,t,r_0\)，和为 \(m_0\) |
| \(GV,VW,GX,XZ\) | \(U,U',V,V'\) |
| \(HP,HQ,NS\) | \(P_1,P_2,S_0\) |
| \(LF,RG\) | \(F_0,G_0\) |

为避免重复计算径向尺度，以下在 \(m_0=1\) 截面上积分，但先保留 \(m_0\) 来检查齐次性。以 \(m_0/\varepsilon\) 为原始三长度之和，截面测度是 \(d\ell\,dt\) 在 \(\ell+t<1\) 上的普通测度，另有径向 \(d\log\varepsilon\) 及总长度幂。其余变量均作三角形伸缩，径向的对数 Jacobian 为 1。令
\[
 \begin{aligned}
 L_1&=A(U+U')+P_1j,& L_2&=\bar A(V+V')+P_2 k',\\
 w_1&=P_1j/L_1,& w_2&=P_2 k'/L_2,\\
 s_1&=1/(AxU),&s_2&=1/(\bar A yV),\qquad s_3=1/(xyS_0),\\
 W&=s_1+s_2+s_3,& D_0&=1+\ell(x+y),\\
 D_H&=\frac{W(1+F_0+G_0)+1/(A\bar A)}{xy s_1s_2s_3},
 &D_N&=D_0\left[D_0+m_0(j+k')\right].
 \end{aligned}
\]
由 (22b.1)–(22b.3)，
\[
 \varepsilon T_i\longrightarrow L_i,\qquad
 \varepsilon^2 D_f\longrightarrow D_H D_N,\qquad
 \varepsilon \rho\longrightarrow w_1 w_2\,m_0/D_N .
 \tag{27.6}
\]

可用下述消元核对 (27.6)。将 \(Q_f\) 按 \((a,\bar a),(x,y),(j,\mathsf k)\) 分块，将 \(x,y\) 两行各乘 \(\varepsilon\)。这两行的本块趋于
\[
 D_{xy}=\begin{pmatrix}AU+S_0y&-S_0y\\-S_0x&\bar A V+S_0x\end{pmatrix},
\]
对第一块的两列为 \(-\operatorname{diag}(AU,\bar A V)\)，对最后两列为零。第一块两行对第二块为 \(-\operatorname{diag}(xU,yV)\)，本块为
\[
 I+\operatorname{diag}(xU,yV)
 +(F_0+G_0)
 \begin{pmatrix}\bar A&-\bar A\\-A&A\end{pmatrix}.
\]
前四阶行列式是 \(D_H\)。最后两列在前四行的极限均为零，最后两行的本块为
\[
 D_0 I+m_0\begin{pmatrix}k'&-k'\\-j&j\end{pmatrix}.
\]
它的行列式是 \(D_N\)，其逆的右上元为 \(m_0 k'/D_N\)。在 \(Z\) 的最高阶，只需用 \(V_{1j},V_{2\mathsf k}\) 的 \(P_1,P_2\) 项。对 \(V_2\) 中的 \(\varepsilon^{-2}\) 端，前四行逆元额外受抑制。其余端点的乘积至多给 \(\varepsilon^{-2}\)，故得到 (27.6)。

记
\[
  \eta=2h+1,\quad \kappa=5h-12,\quad \lambda=1-10b,\quad
  T=2(h-d)+(h-1)=2+7b,\qquad a_u=-2-5b .
\]
略去 \(z^b\) 后要取的幂是 \(-\lambda\)。将 \(z/\varepsilon\) 作为 Mellin 变量，物理角核 (25b.2) 给
\(\Gamma(\lambda)\Gamma(\eta-\lambda)^2/\Gamma(2\eta+\kappa-\lambda)\)，另乘
\((w_1w_2m_0/D_N)^{-\lambda}\)。其余积分都在正实轴上，惟 \(A\) 在 \((0,1)\) 及三长度用上述截面。端点的 Beta 与 Gamma 运算先对各幂作独立移位。

1. 对 \(P_1,U'\) 顺次积分，原权 \(L_1^{-\eta}w_1^{-\lambda}\) 给
\[
    \frac{\mathrm B(1-\lambda,\eta-1)}{jp A}(AU)^{-p}.
\]
另一臂同样处理。
2. 用 \(s_i\) 替代 \(U,V,S_0\)。合并 \(D_H^{-h}\) 与其余幂后，三者的对数测度指数为 \(h-d,h-d,h-1\)。先积分 \(s_i/W\)，再积 \(W,F_0,G_0\) 后得到
\[
 \frac{\Gamma(h-d)^2\Gamma(h-1)\Gamma(h-T)\Gamma(T-2)}
      {\Gamma(h)\Gamma(T)} .
\]
这里已经将 \((A\bar A)^{h-T}\) 移入 \(A\) 测度。两臂留下的 \(A,\bar A\) 对数指数均为 \(h-2+h-T=a_u\)，相应积分为 \(\mathrm B(a_u,a_u)\)。
3. \(x,y\) 的对数测度指数各为 \(\alpha\)，\(j,k'\) 的各为 \(b\)。两个份额积分给 \(\mathrm B(\alpha,\alpha)\mathrm B(b,b)\)。令 \(t_0=m_0(j+k')/D_0\)，先积 \(t_0\)，再积 \(\ell(x+y)\)，得到
\[
           \mathrm B(2b,9b)\,\mathrm B(R,2-2\lambda-R).
\]
长度只余 \(\ell^{-R}m_0^{-2b-\lambda}\)，加上三长度的尺度次 \(3\) 得 \(3-R-2b-\lambda=0\)，与取径向极点一致。截面积分为 \(\mathrm B(1-R,2)\)。

故正参数侧的结果为
\[
 \begin{aligned}
 C_f={}&
 \frac{\Gamma(h-d)^2\Gamma(h-1)\Gamma(h-T)\Gamma(T-2)}
      {\Gamma(h)\Gamma(T)}\,
 \frac{\mathrm B(a_u,a_u)\mathrm B(\alpha,\alpha)}{p^2}
 \,\mathrm B(b,b)\,\mathrm B(1-R,2)\\
 &{}\times\mathrm B(R,2-2\lambda-R)\,\mathrm B(2b,9b)
 \,\mathrm B(1-\lambda,\eta-1)^2
 \frac{\Gamma(\lambda)\Gamma(\eta-\lambda)^2}{\Gamma(2\eta+\kappa-\lambda)}.
 \end{aligned}
\]
将每个 Beta 展开，使用 \(\Gamma(x+1)=x\Gamma(x)\) 和反射公式，精确得到
\[
           \Gamma(h) C_f=\mathcal F\sin\pi(\gamma-b).
 \tag{27.7}
\]
这里的 \(\Gamma(h)\) 只恢复了第 27.1 节的反冲规范。这一计算直接针对原图的全实切口。虚切口及变体仍由第 25b 节的匹配与第 6 节的软核确定。

## 27.4　复核与结论范围

[复算脚本](../src/soft6_gamma.py)把每个 \(\Gamma(n+cb)\) 化到 \(\Gamma(1+cb)\) 后精确比较 (27.7)，以同一方法提取 (27.2) 的首极。四个实维数参数和一个复参数的附加数值检查同时比较 (27.7) 和两切口之和，相对差均小于 \(10^{-72}\)，见[记录](../results/soft6_gamma.json)。

本节证明独立幂标识下的特定七体加八体系数非零，包括它在一般 \(b\) 下的物理边幂取值。没有说单位边幂处的全部 \(m=11\) 项都已列在这张表。特别是不能把 (27.2) 在 \(b=0\) 展开出的 \(L^8\) 直接写进物理截面。这个标量例子也没有 QCD 的分子与颜色求和。
