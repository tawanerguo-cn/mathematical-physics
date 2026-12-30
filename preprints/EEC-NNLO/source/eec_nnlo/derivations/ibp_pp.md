# 带测量的参数 IBP、三体反项和双初级探测器的三阶闭式

## 结论与适用域

沿用 [统一约定](conventions.md)，令 \(\tau=1-z\)。下文只取 \(0<z<1\)，所有对数和多对数取实物理支。PP 表示两台探测器分别测到与电磁流相连的初级 \(q,\bar q\)。定义
\[
{\cal E}_{PP}\big|_{\text{各阶最高味数}}
=a C_F A_{PP}+a^2 C_F T_F n_f B_{PP}
+a^3 C_F (T_F n_f)^2 C_{PP}.
\]
只在各阶最高味数的非 singlet 部分使用这个初级标记，保留次级味独立求和，省去同味交换干涉等较低味数多项式。初级对的无序重数为 1。三阶 PP 在每个内点独自有限。PS 和 SS 必须另外计入物理总和。

[ibp_pp.json](../results/ibp_pp.json) 给出 \((Q_0,Q_1,Q_2,B_{PP},C_{PP})\) 的全角闭式。每个对象表示键对应的单项式乘值对应的有理函数，再对所有键求和。符号 lz、lt、L2z、L3z、L3t、zeta2、zeta3 依次是
\(\log z,\log\tau,\operatorname{Li}_2(z),\operatorname{Li}_3(z),\operatorname{Li}_3(\tau),\zeta_2,\zeta_3\)。
[ibp_pp.py](../src/ibp_pp.py) 中 pp(z) 直接返回 \((A_{PP},B_{PP},C_{PP})\)。结果只需权重至三，系数由有理分式分解和解析单积分得出，无拟合参数。

## 1. 规约与辐射流

取 \(Q=1\)，所有四动量按 \(Q\) 缩放。\(p,r\) 为初级腿，\(k=p_3+p_4\) 为被切开的次级对，\(m=k^2\) 表示虚质量的平方。令
\[
x=2p\cdot q,\quad y=2r\cdot q,\quad
U=(p+k)^2=1-y,\quad V=(r+k)^2=1-x,\quad W=2p\cdot r.
\]
带色因子 \(g_s t^a\) 的辐射流，剥掉色和耦合后是
\[
\bar u(p)\left[\gamma^\nu\frac{\gamma\cdot(p+k)}{U}\gamma^\mu
-\gamma^\mu\frac{\gamma\cdot(r+k)}{V}\gamma^\nu\right]v(r).
\]
\(\nu\) 与 \(k\) 缩并时两图给出相反的 Born 流，\(\mu\) 与 \(q\) 缩并同理。因此可用两个 \(-g\) 收缩自旋和。PP 的测量不依赖次级对的相对方向，后者可以完整积分。对 PS、SS 做同样替换会丢失偏振关联。

取 CDR，Born 迹为 \(2(d-2)\)，用 \(d\) 维 Born 的相空间、色和自旋归一化，整体系数在最后取四维极限。令 \(a_1=p+k,\ a_2=r+k\)。第一图平方的分子为 \(2(d-2)^2(UV-m)\)，换腿给出相同分子。两图的交叉迹（未乘相对负号）为
\[
\operatorname{tr}[(\gamma\cdot p)\gamma^\nu(\gamma\cdot a_1)\gamma^\mu
(\gamma\cdot r)\gamma_\nu(\gamma\cdot a_2)\gamma_\mu]
=-4(d-2)W(1+m)-2(d-4)(d-2)(UV-m).
\]
可用 \(\gamma^\nu\gamma^\alpha\gamma^\mu\gamma^\beta\gamma_\nu
=-2\gamma^\beta\gamma^\mu\gamma^\alpha+(4-d)\gamma^\alpha\gamma^\mu\gamma^\beta\)
直接化简。剥掉 \(2g_s^2 C_F\) 后得到
\[
F_\epsilon=(1-\epsilon)(UV-m)(U^{-2}+V^{-2})
+\frac{2W(1+m)-2\epsilon(UV-m)}{UV}.
\]
独立对照了 [Gnendiger 等，arXiv:1705.01827v2](https://arxiv.org/pdf/1705.01827v2) 正文第 11 页、PDF 第 12 页式 (2.22a)。将 \(s_{13},s_{23},s_{12}\) 依次代为 \(U,V,W\) 并取 \(m=0\)，括号和上述无质量表达式相同。含 \(m\) 公式由前述迹推得。

固定 \(m\) 时，三体相空间除以 Born 两体相空间得到
\[
\frac{d\Phi_3}{\Phi_2}=\frac{(4\pi)^\epsilon}{16\pi^2\Gamma(1-\epsilon)}
 [W(UV-m)]^{-\epsilon}\,dx\,dy.
\]
这里可先积去 \(k\)，令相对角为 \(\chi\)，利用 \(\delta(1-x-y+xy(1-\cos\chi)/2-m)\) 积去相对角。
角测度 \(\sin^{-2\epsilon}\chi\) 结合能量幂得到所示 Gram 因子。
\(2 g_s^2=16\pi^2 a\) 的维数因子按 \(\overline{\rm MS}\) 为
\((4\pi)^{-\epsilon}e^{\gamma_E\epsilon}\)。
因此
\[
D=zxy-W,\qquad \delta(z-W/(xy))=xy\delta(D),\qquad
W=zxy,\quad m=1-x-y+zxy,\quad UV-m=\tau xy .
\]
无序对的测量权重和换元给出 \((xy)^2/2\)。
正能量区域是 \(0<x<1,\ 0<y<Y=(1-x)/(1-zx)\)，其中 \(m>0,\ k^0=(2-x-y)/2>0\)，切开末态均取正能壳。
若保留为反向幺正性割线，定义
\[
[D^{-n}]_c=\frac{(D-i0)^{-n}-(D+i0)^{-n}}{2\pi i}
=\frac{(-1)^{n-1}}{(n-1)!}\delta^{(n-1)}(D).
\]
在固定 \(x,y,W\) 下，\(\partial_z[D^{-n}]_c=-nxy[D^{-n-1}]_c\)。
本计算先消去测量割线，再沿边界相切向量做参数 IBP，避免高次割线直接相乘。

## 2. 三体带测量 IBP 与三阶树级耦合反项

先置 \(m=0\)。对任一被测对取 \(x=t,\ y=(1-t)/(1-zt),\ 0<t<1\)。测量余下 Jacobian 是 \(1/(1-zt)\)。定义 \(u=1-zt\)，
\[
P_\epsilon(z)=\frac{e^{\gamma_E\epsilon}}{\Gamma(1-\epsilon)}(z\tau)^{-\epsilon},\quad
T_n=\int_0^1dt\,u^n\left[\frac{t(1-t)}u\right]^{-2\epsilon}.
\]
对 \(q\bar q\) 用 \((U,V,W)=(1-y,1-t,zty)\)，对单个 \(qg\) 用 \((zty,1-t,1-y)\)。
将 \(t^2 y^2 F_\epsilon/(2u)\) 按 \(u\) 作 Laurent 展开只需 \(T_{-4},\dots,T_2\)。交换 \(q\leftrightarrow\bar q\) 保持测量，故后者重数 2。

在 \(u\in(\tau,1)\) 对 \((1-u)(u-\tau)u^n [t(1-t)/u]^{-2\epsilon}\) 取全导数得
\[
-(n+2-2\epsilon)T_{n+1}+(n+1)(1+\tau)T_n-(n+2\epsilon)\tau T_{n-1}=0 .
\]
选择 \(n=-3,\ldots,1\)，约化到 \(\mathbf T=(T_0,T_{-1})^\mathsf T\)。由
\(z\partial_z T_n=(n+2\epsilon)(T_n-T_{n-1})\) 得到
\[
\partial_z\mathbf T=\frac1z
\begin{pmatrix}2\epsilon&-2\epsilon\\ (1-2\epsilon)/\tau&2\epsilon-1\end{pmatrix}\mathbf T,
\quad
T_n=B(1-2\epsilon,1-2\epsilon)\,
{}_2F_1(-n-2\epsilon,1-2\epsilon;2-4\epsilon;z).
\]
\(z=0\) 取正规解，两个初值均为上式的 Beta 因子。
三个奇点 \(0,1,\infty\) 的局部指数依次是 \((0,4\epsilon-1),(0,0),(-2\epsilon,1-2\epsilon)\)，无穷处按 \(1/z\) 计。若参数落在共振值，使用 Euler 积分解析延拓。
以 \(A^{(d)}=C_F P_\epsilon(\text{PP 行}+2\text{qg 行})\mathbf T\) 写出三体树项，其中两行有理系数见 [ibp_de.json](../results/ibp_de.json) 的 3/pair_coeff。由
\(a_0 S_\epsilon \mu^{-2\epsilon}=a-\beta_0 a^2/(2\epsilon)+[\beta_0^2/(4\epsilon^2)-\beta_1/(8\epsilon)]a^3\)（\(S_\epsilon=(4\pi)^\epsilon e^{-\gamma_E\epsilon}\)）可直接提取
\[
C_{\rm tree\,CT}=\left(\frac{\beta_0^2}{4\epsilon^2}-\frac{\beta_1}{8\epsilon}\right)A^{(d)}.
\]
这是以裸振幅展开时单独的耦合反项。对已重整化的三体振幅不得再加一次。
[ibp_three.json](../results/ibp_three.json) 给出九个点的 \(A^{(d)}/C_F\) 至 \(\epsilon^2\)，以及此反项所有非零颜色分量至有限项。

## 3. 次级切口和虚泡的归一化

在虚胶子静止系对两体衰变 \(\operatorname{tr}[(\gamma\cdot p_3)\gamma^\mu(\gamma\cdot p_4)\gamma^\nu]\) 取角平均。
横向投影的迹为 \(2(d-2)m\)，除以 \(d-1\) 给出单个横向自由度的系数。
乘两体相空间
\((4\pi)^\epsilon\Gamma(1-\epsilon)m^{-\epsilon}/[8\pi\Gamma(2-2\epsilon)]\)，
胶子传播子平方 \(m^{-2}\)、质量积分 \(dm/(2\pi)\) 及 \(g_s^2 T_F n_f\)，得到剥去 \(a T_F n_f\) 的切口
\[
dm\,m^{-1-\epsilon}\rho_\epsilon,\qquad
\rho_\epsilon=\frac{2(1-\epsilon)}{3-2\epsilon}
\frac{e^{\gamma_E\epsilon}\Gamma(1-\epsilon)}{\Gamma(2-2\epsilon)}
=b(1+c\epsilon+O(\epsilon^2)),\quad b=\frac23,\quad c=\frac53.
\]
次级粒子和反粒子可区分。若次级同味，从完全对称化平方中的独立发射图模方取这一项，交换干涉的味数较低。
未重整化泡只有 \((-m-i0)^{-\epsilon}\) 的尺度幂。以正的切口谱密度定义一次传播子插入为
\(-\int_0^\infty ds\,\rho_\epsilon s^{-\epsilon}/(s-m-i0)\)，
在 \(0<\Re\epsilon<1\) 积分再延拓得到
\[
-\rho_\epsilon\frac{\pi}{\sin\pi\epsilon}(-m-i0)^{-\epsilon},
\quad {\rm Re}=-\frac{K_\epsilon}{\epsilon}m^{-\epsilon},
\qquad K_\epsilon=\rho_\epsilon\pi\epsilon\cot(\pi\epsilon).
\]
两侧切口给出干涉因子 2。无尺度的外腿真空极化在纯维数正规化下取零。
三体一圈裸振幅的非 singlet 主色电荷流没有独立 \(n_f\) 圈，二圈普通内线只有一个可插入的夸克泡。五体树最多产生一个独立次级味。因而 \(n_f^2\) 只需上面的四体切口乘泡、四体树的耦合反项以及三体树的二阶耦合反项。
在这些项中电荷和均因 Born 归一化相消。

## 4. 四体双初级积分的 IBP

定义带调节指数 \(\nu\) 的生成函数
\[
Q(\nu,\epsilon)=-\nu P_\epsilon\int_0^1dx\int_0^Ydy\,
\frac{(xy)^{2-2\epsilon}}2 F_\epsilon m^{-1-\nu}.
\]
先在 \(\Re\nu<0\) 取积分，\(\nu\to0\) 时 \(-\nu m^{-1-\nu}\) 在有限区间收敛到下端点的单位 delta。于是
\(Q(0,\epsilon)=A_{PP}^{(d)}/C_F\)，这里右边表示三体 PP 树项剥掉 \(C_F\)。在 \(z\) 的紧内区间，置 \(h=m/(1-x),\ y=Y(1-h)\)，消去 \(h=0\) 的常数后可逐项在 \((\nu,\epsilon)=(0,0)\) 附近展开。唯一还需留意的是 \(x,h\) 同时趋零时 \(1-y\) 趋零。利用 \(x+h\) 的下界和 \(x^{3-2\epsilon}\) 抑制即可控制该角。另一端 \(x\to1\) 的最坏行为是 \((1-x)^{1-2\epsilon-\nu}\)。
这里的 \(Q\) 是质量 Mellin 函数，绝对能标在前面固定为 1。

令 \(r=x/(1-x),\,s=y/(1-y),\,N=4-2\epsilon,\,B=N-\nu\)（此节 \(B\) 是指数），则
\(m=(1-\tau rs)/[(1+r)(1+s)]\)。
取
\[
I_{ij}=\int_{r,s>0,\ \tau rs<1}\!\!
\frac{(rs)^{N-1}(1-\tau rs)^{-1-\nu}}
{(1+r)^{B+i}(1+s)^{B+j}}\,dr\,ds.
\]
PP 中可以用 \(r\leftrightarrow s\) 交换。只需
\[
(A,M,L,X,J,H,K)=(I_{-2,-1},I_{-2,0},I_{0,1},I_{-1,1},I_{-1,-1},I_{-1,0},I_{0,0}).
\]
其余不可约分子仅有 \(rs\)，可用
\(E_{ij}=I_{i-1,j-1}-I_{i-1,j}-I_{i,j-1}+I_{ij}\) 表示。参数 IBP 的两个向量场分别是
\((r,-s)\) 和 \((r(1-\tau rs),0)\)，都与 \(\tau rs=1\) 边界相切。正能量域的其余边界由幂次保证无漏项。在上述收敛区域全导数给出
\[
\begin{split}
0&=(j-i) I_{ij}+(B+i)I_{i+1,j}-(B+j)I_{i,j+1},\\
0&=(N-B-i)I_{ij}+(B+i)I_{i+1,j}
-\tau[-i E_{ij}+(B+i) E_{i+1,j}].
\end{split}
\]
第一式选 \((-2,-1),(-1,0)\)，第二式选 \((-1,0),(0,0)\)。解出四行，特别有
\[
M=\frac{(1+\nu+\tau(2B-3))H+z(B-1)K}{\tau(B-2)},\quad
Q=-\nu P_\epsilon[(1-\epsilon)\tau M+(z^2-\epsilon\tau)J+2z\tau H+z^2K].
\]
所有矩阵以行顺序保存在 [ibp_de.json](../results/ibp_de.json)，reduce 是原积分向量到基向量的系数矩阵。测试中的三个素域上三体、四体选定 IBP 矩阵的秩分别为 5、4，解析矩阵乘积也逐项验零。这是这些行决定的封闭基，未声称它们对完整积分族给出最小主积分数。

通过先用 \(\tau r\) 替换 \(r\) 固定边界可得
\(\tau\partial_\tau I_{ij}=(B+i-N)I_{ij}-(B+i)I_{i+1,j}\)。
故 \(\mathbf I=-\nu(J,H,K)^\mathsf T\) 满足
\[
\frac{d\mathbf I}{dz}=\left[\frac{1}{z}
\begin{pmatrix}0&0&0\\0&0&0\\0&B-1&1-N-B\end{pmatrix}
+\frac{1}{\tau}\begin{pmatrix}
1+\nu&B-1&0\\0&1+\nu&B-1\\0&0&0
\end{pmatrix}\right]\mathbf I .
\]
\(0,1,\infty\) 指数分别是 \((0,0,1-N-B),(0,-1-\nu,-1-\nu),(1+\nu,N,N)\)。测量后的两体角平均只留线性因子和双线性因子，最大约束 \(\tau rs=1\) 是有理曲线，以下显式解也排除了本子族需要椭圆周期的可能。

令 \(\lambda=B-1,\ P=\Gamma(N)\Gamma(1-\nu)/\Gamma(B),\ h=B_{\rm Euler}(\lambda,N)\)。
在 \(z=0\) 的正规边界为
\[
\mathbf I(0)=P
\begin{pmatrix}
h\,{}_3F_2(1,\lambda,N;\lambda+1,\lambda+N;1)\\h\\B_{\rm Euler}(\lambda+1,N)
\end{pmatrix}.
\]
数值解把上述矩阵写为 \(M_0/z+M_1/(1-z)\)，从该边界递推
\((n-M_0)\mathbf I_n=M_1\sum_{k=0}^{n-1}\mathbf I_k\)。
系数定义在一般参数处，特殊共振点需延拓。

## 5. 解与三阶极点消去

给出验证边界及任意阶展开所需的 Euler 解。令 \(D=\tau\partial_\tau\)，
\[
H_\eta=\tau^N\int_0^1 ds\,\frac{s^{N-1}(1-s)^{\eta-1}}{(1-zs)^N},
\qquad J_\eta=\tau^\eta\int_\tau^\infty dt\,t^{-1-\eta}H_\eta(t).
\]
函数 \(H_\eta(t)\) 指以 \(t\) 替换 \(\tau\)，同时 \(z=1-t\)。正实轴上积分实且收敛。对 \(I_{i0}\) 先做 \(s\) 积分，用
\({}_2F_1(B,N;N-\nu;-1/(\tau r))=(1+1/(\tau r))^{-N}\)
即可得 \(-\nu I_{i0}=P\tau^{-N}H_{B+i}\)。
又 \((\lambda-D)J_\lambda=H_\lambda\)，从而
\(-\nu J=P\tau^{-N}\lambda J_\lambda\)。积分常数由 \(\tau^{-\lambda}J_\lambda\to0\) 于 \(\tau\to+\infty\) 决定。具体而言，原 \(I_{-1,-1}\) 令 \(u=\tau rs\) 后，尺度积分核为
\(B_{\rm Euler}(\lambda,\lambda){}_2F_1(\lambda,\lambda;2\lambda;1-u/\tau)\)，在大 \(\tau\) 下仅对数增长。边界的 \({}_3F_2\) 由 \(J_\lambda(1)\) 代入 \(v=1/t\) 后逐项积分得到。也可将原函数写作
\[
J_\eta=\tau^N\int_0^1 ds\,
\frac{s^{N-\eta-1}(1-s)^{\eta-1}}{(1-zs)^N}
\int_0^s\frac{u^{\eta-1}}{1-u}\,du .
\]

用裸切口和反项相加，剥去本节前定义的色因子后，
\[
B_{PP}=\lim_{\epsilon\to0}\frac{bQ(0,\epsilon)-\rho_\epsilon Q(\epsilon,\epsilon)}{\epsilon},
\quad
C_{PP}=\lim_{\epsilon\to0}
\frac{b^2Q(0,\epsilon)-2b\rho_\epsilon Q(\epsilon,\epsilon)
+\rho_\epsilon K_\epsilon Q(2\epsilon,\epsilon)}{\epsilon^2}.
\]
这里依次对应三体树反项、四体树反项、切开泡再乘一个虚泡。幂次 \(a^3\) 的第一项相对 \(a\) 有两个反项阶次，第二项相对 \(a^2\) 有因子 2。没有 \(1/\epsilon^4,1/\epsilon^3\) 的来源。
写 \(Q(\nu,\epsilon)=\sum q_{ij}\nu^i\epsilon^j\)。双极点按 \(1,-2,1\) 抵消，单极点除以 \(b^2\) 后分别为
\(q_{01},-2(cq_{00}+q_{01}+q_{10}),2cq_{00}+q_{01}+2q_{10}\)。
有限项中的 \(q_{02},q_{11}\)、\(\rho_\epsilon\) 二次项也全部消去，见 pole_audit 的符号验算。此后才可用 \(\epsilon=0\) 的 \(Q_j=q_{j0}\)。
\[
\boxed{\quad A_{PP}=Q_0,\qquad B_{PP}=-b(cQ_0+Q_1),\qquad
C_{PP}=b^2[(c^2-\pi^2/3)Q_0+2cQ_1+2Q_2].\quad}
\]

## 6. 化为闭式多对数

用 \(I_{00}-\tau E_{00}=zK+2\tau H-\tau J\) 另表示含 \(m\) 的移位项。它恰为 \(\nu\to\nu-1\) 的 \(I_{-1,-1}\)。
结合上式可在 \(N=4,\lambda=3-\nu\) 写成
\[
Q(\nu,0)=\frac{6\Gamma(1-\nu)}{\tau^4\Gamma(4-\nu)}
\left[\tau H_{2-\nu}
+\frac{z}{\tau}\left((1+\tau)H_{3-\nu}-\frac{z}{3-\nu}D H_{3-\nu}\right)
+\nu\frac{z^2}{\tau}J_{4-\nu}\right].
\]
剥出 \(\tau^4\) 后，两个 \(H\) 的核分别为
\(s^3(1-s)^{1-\nu}/(1-zs)^4,\ s^3(1-s)^{2-\nu}/(1-zs)^4\)，
\(D H_{3-\nu}\) 为 \(4s^3(1-s)^{3-\nu}/(1-zs)^5\)。
记 \(L=-\ln(1-s),\ P_j=\sum_{k=1}^3s^k/k^j\)，则
\[
\frac{J_{4-\nu}}{\tau^4}
=\int_0^1\frac{(1-s)^3\,ds}{s(1-zs)^4}
\big[L-P_1+\nu\{L(L-P_1)+\operatorname{Li}_2(s)-P_2\}\big]+O(\nu^2).
\]
所有原函数因此只需有理分式和三类积分。定义 \(R_{nr}(x)=\int_0^1ds\,(-\ln s)^r/(1-xs)^n\)，则
\[
R_{nr}(x)=\frac{r!}{x}\sum_{j=0}^{n-1} [k^j]\binom{k+n-2}{n-1}\operatorname{Li}_{r+1-j}(x),\qquad
V_{nr}=\int_0^1ds\,\frac{L^r}{(1-zs)^n}=\tau^{-n}R_{nr}(-z/\tau).
\]
\(R\) 可先在 \(|x|<1\) 展开再沿负实轴延拓。
对 \(T_n=\int_0^1ds\,\operatorname{Li}_2(s)/(1-zs)^n\)（此处临时复用 \(T\)）有
\[
T_1=\frac{-\zeta_2\ln\tau-\operatorname{Li}_3(z)-\frac12\ln z\ln^2\tau
-\ln\tau\operatorname{Li}_2(\tau)-\zeta_3+\operatorname{Li}_3(\tau)}{z},
\quad
T_{n>1}=\frac{\zeta_2(\tau^{1-n}-1)}{(n-1)z}-\frac1{n-1}\sum_{j=1}^{n-1} V_{j1}.
\]
第一式由 \(\sum H_k z^k/k^2\) 生成函数得到，第二式对在 \(s=0\) 取零的有理原函数分部积分。余下 \(1/s\) 对应
\(\int L^r/s=r!\zeta(r+1)\) 或 \(\int\operatorname{Li}_2(s)/s=\zeta_3\)。
程序用
\[
\operatorname{Li}_3(-z/\tau)=\zeta_3+\zeta_2\log\tau-\tfrac12\log z\log^2\tau
+\tfrac16\log^3\tau-\operatorname{Li}_3(z)-\operatorname{Li}_3(\tau)
\]
消去负实参数，可通过微分与 \(z=0\) 边界直接验证。由此得到 JSON 内全部精确系数。

## 7. 独立数值检验、端点和矩

独立检查保留原始能量分数。令 \(h=m/(1-x)\)，\(d_x=1-zx\)，
\(\xi=Y/(1-Y),\ R=x^3Y^3/d_x,\ F=R\tau/(1-x)^2,\ G=Rz/[(1-x)(1-Y)]\)。
在四维，\(Q=-\nu\int dx\,(1-x)^{-\nu}\int dh\,h^{-1-\nu}f(h)\)，其中
\[
f(h)=(1-h)^3\left[F+G\frac{1+(1-x)h}{1+\xi h}\right].
\]
减去 \(f(0)\) 后，\([f(h)-f(0)]/h\) 为二次多项式加常数乘 \((1-h)^3/(1+\xi h)\)。无对数及含 \(\ln h\) 的积分分别用 \(\ln(1+\xi)/\xi,\ \operatorname{Li}_2(-\xi)/\xi\) 递推，其余 \(x\) 用独立 tanh-sinh 求积。该路径不调用 IBP 矩阵和前述 \(H,J\) 解。九点 42 位工作精度的 \(C_{PP}\) 最大绝对偏差约 \(7.35\times10^{-40}\)，见 [ibp_check.json](../results/ibp_check.json)。共同使用辐射振幅和真空极化归一化，不把此检查理解为独立振幅计算。

在一般非零 \(\epsilon,\nu\) 下，用 \(y/Y\) 做 Euler 积分再一维求积，与 Taylor DE 在三个点上比较。四体最大绝对差小于 \(2\times10^{-37}\)，三体小于 \(6\times10^{-33}\)。见 [ibp_de.json](../results/ibp_de.json)。这里比较的是相应精度下的观测偏差，打印的零只表示在该精度下未分辨。小 \(z\) 闭式会相消，求值器自动加 \(20+\lfloor-6\log_{10}z-2\log_{10}\tau\rfloor\) 保护位，输入近端点数字宜用字符串或足够精度的 mpf。

单个 PP 的端点为
\[
C_{PP}(0^+)=\frac{549}{1000}-\frac{\pi^2}{135},\qquad
\tau C_{PP}=-\tfrac49 l^3+\tfrac29 l^2+
\left(\tfrac{398}{81}-\tfrac{4\pi^2}{9}\right)l
-\tfrac{2077}{243}+\tfrac89\zeta_3+\tfrac{20\pi^2}{27}+o(1),\quad l=\ln\tau.
\]
前一极限也可用 \(Q(\nu,0)|_{z=0}=B_{\rm Euler}(4,2-\nu)\,6\Gamma(1-\nu)/\Gamma(4-\nu)\) 求出。两式均只约束 PP。

对 \(6z^{1+k}(1-z)\) 的积分，先统一乘 \(z^\delta\) 再按单项式做 Mellin 积分。令 \(\mathcal M_s[f]=\int_0^1z^{s-1} f(z)\,dz,\ s=n+\delta\)。
\(\mathcal M_s[\ln^r\tau]=\partial_b^r B(s,1+b)|_{b=0}\)。
\(\mathcal M_s[\operatorname{Li}_j(z)]=(\zeta_j-\mathcal M_s[\operatorname{Li}_{j-1}(z)])/s\) 对 \(j=2,3\) 成立。
设 \(U(s)=s\mathcal M_s[\operatorname{Li}_3(\tau)]\)，则
\(U(0)=\zeta_3,\ U'(0)=-\zeta_2^2/2,\ U(s)-U(s-1)=-\psi'(1+s)/s\)。
这些式子在收敛半平面证明后作亚纯延拓。其余混合项用 Euler 反射恒等式和对 \(s\) 微分。程序精确展开并检查总和的负次幂全部抵消。[ibp_moments.json](../results/ibp_moments.json) 收录 \(k=0,1,2\)，特别有
\[
6\int_0^1 z(1-z)(A_{PP},B_{PP},C_{PP})\,dz=
\left(\frac76,-\frac{521}{108},\frac{19589}{972}-\frac{14\pi^2}{81}+\frac43\zeta_3\right).
\]
这些结果不含接触项。

## 8. 复算和调试记录

从项目根目录依次执行 python src/ibp_pp.py --derive、python src/ibp_check.py、python src/ibp_de.py、python src/ibp_three.py、python src/ibp_moments.py、python tests/test_ibp.py -v。五个回归测试涵盖半角、近端点、矩、非零维参数与极点。
早期调试时，若将 \(H_\eta\) 的 \(s^{N-1}(1-s)^{\eta-1}\) 互换且分母不换，\(A_{PP}(0.99)\) 会变为负值，直接三体积分可排除。另一个错误是 \(T_{n>1}\) 原函数漏减下端点，表现为 \(C_{PP}(0.01)\) 约 \(-49.5\)。修正后为 \(0.48768279399419687\)。符号计算中先对超越单项式通分再约分，比直接对完整表达式逐项展开更快。矩计算采用固定阶 Laurent 多项式，绕过通用级数简化耗时。

新增直接维数检验可运行 `python src/ibp_regulated.py`，输出 [ibp_regulated.json](../results/ibp_regulated.json)。取 50 位工作精度，用未展开的 DE 解分别计算三个切口，包括各自的 \(1/\epsilon^2\)。在 \(z=0.05,0.5,0.9\) 以及 \(\epsilon=-10^{-2},-10^{-5},-10^{-10},-10^{-11}\) 直接相加。用最后两项作一次外推，所得 \(C_{PP}\) 与闭式的最大绝对偏差为 \(3.55\times10^{-18}\)。这是有限调节参数下的相消检查，和上述直接四维质量减除不同。字符串输入在首次转高精度数前额外增加字符串长度加 12 位，覆盖距背对背端点 \(10^{-66}\) 的回归例。加入[高阶极点](ibp_poles.md)测试后共有 8 项。
