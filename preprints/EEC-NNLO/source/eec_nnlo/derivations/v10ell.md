# 五体交叉核的完整分子联合球谐约化

本节在 [第九轮的两方向坐标](v9ell.md) 上解除所选分子必须是标量球面链的限制。先求对**任意多项式分子**的投影公式，再把原始 RRg 中逆质量掩码恰为 \(E=(5,10,20,24,29,30)\) 的整个合并块代入。固定标号 0、1 为探测腿。取 Born、CDR、\(h=1-\epsilon=1+\delta\)，\(Q=\mu=1\)，\(a_s=\alpha_s/(2\pi)\)。含 \(\mathcal N_5\)，不另乘 10。完整分母块仍是非规范不变的有极点对象，不与有限天线贡献相加。

## 1. 角向因子化

在剩余三腿总动量 K 的静系，记两探测方向为 i、j，\(t=i\cdot j=1-2T\)，两独立旁观方向为 n、m，均用欧氏单位向量。写 \(d(u,v)=(1-u\cdot v)/2\)，
\[
 A=d(i,n),\ B=d(j,m),\ C=d(i,m),\ D=d(j,n),\quad U=d(n,m),\ X=1-U.
\]
旁观能量 \(w,y=(1-w)/(1-wU)\)，这里 w 独立。沿用 [第七轮](v7energy.md) 的 \(a,b,c,S\)。十个不变量按字典序为
\[
 c,awA,ayC,a(1-wA-yC),bwD,byB,b(1-wD-yB),S(w+y-1),S(1-y),S(1-w).
\]
故分母是 \(abS^2(S+a)(S+b) AB X w^2(1-w)^2/(1-wU)^2\)。[多项式代入](../src/v10ell.py) 后 FFF 为零，FAA 为 FFA 的负一半。[FFA 数据](../results/v10ell.json) 每行依次为 \((a,b,c,S,w,y,A,B,C,D,\delta)\) 的指数及有理数。944 行只需 19 种外幂、11 对能量幂和 36 个角张量，实际径向与角组合共 97 种。

对项 \(w^r y^s A^i B^j C^p D^q\)，此处 i、j 作指数。w 的 Euler 积分把旁观部分精确化为
\[
 \left\langle A^{i-1}D^q B^{j-1}C^p F_{rs}(X)/X\right\rangle_{n,m},\qquad
 F_{rs}(X)=\mathrm B(\alpha,\beta){}_2F_1(\alpha,\beta;\alpha+\beta;1-X),
 \quad (\alpha,\beta)=(2\delta+r,2\delta+s).
\]
角平均均归一，已包含旁观三体总相空间的 Beta 因子。关键是两条交叉边的分子各自仅依赖一个方向，不需要在二者间强制取标量平均。

## 2. 非标量端点的有限递推

令 \(d_s=2h+1\)，\(Q_l\) 为参数 \((d_s-2)/2\) 的 Gegenbauer 多项式，归一 \(Q_l(1)=1\)。取齐次延拓 \(H_l(u,v)=|u|^l|v|^lQ_l(\hat u\cdot\hat v)\)。对左端分布引入生成矩
\[
 I_L(V)=\delta\langle A^{i-1}(n\cdot V)^L\rangle
 =\sum_{b\ge0} c_{L,b}(V^2)^b(i_{\rm axis}\cdot V)^{L-2b}.
\]
当 \(i=0\)，由 Jacobi 的 Rodrigues 公式分部积分得到
\(c_{L,0}=(1+2\delta)L!/(1+2\delta)_L\)。
当 \(i=1\)，仅 \(c_{0,0}=\delta\)。当 \(i=2\)，仅 \(c_{0,0}=\delta/2,~c_{1,0}=-\delta/(2d_s)\)。任意更高非负幂同样只有有限个球谐。对两边作 V 的 Laplacian，利用 \(n^2=1\)，有
\[
 c_{L,b}=\frac{L(L-1)c_{L-2,b-1}-(L-2b+2)(L-2b+1)c_{L,b-1}}
 {2b(d_s+2L-2b-2)} .
\]
不存在的项置零。再令 \(V^2=0\) 只保留无迹张量，构造
\[
 \sum_{k=0}^{\min(l,q)} f_k(i_{\rm axis}\cdot V)^{l-k}(j_{\rm axis}\cdot V)^k=
 \sum_{r=0}^q\frac{(-1)^r{q\choose r}}{2^q{l+r\choose r}}[u^r]I_{l+r}(V+u j_{\rm axis}).
\]
右端交换两轴且用 j、p 代替 i、q 得 \(g_k\)。因 \(H_l\) 对两向量分别无迹，收缩的精确值为
\[
 \delta^2\langle A^{i-1}D^q B^{j-1}C^p Q_l(n\cdot m)\rangle
 =\sum_{k,b} f_k g_b\frac{[u^k v^b]H_l(i+uj,j+vi)}
 {{l\choose k}{l\choose b}}.
\]
[程序](../src/v10ellharm.py) 用三项递推截到 \(u,v\) 总次数四，所有需要的张量恰好覆盖。较高秩只须扩大截断。初稿把取迹分子的第一项系数误写成第二项的系数，使 \(t=1\) 时 \(D=A\) 的恒等式在 \(l=2\) 失效。已更正，回归在实和复维数检查该退化及下文的独立四极点。

## 3. 径向矩与外积分

球谐的重数为 \(d_l=(2l+1+2\delta)(1+2\delta)_l/[(1+2\delta)l!]\)。径向系数（额外乘 \(\delta^2\)）是
\[
 J_l=\frac{(-1)^l d_l\delta^2}{\mathrm B(h,h)}
 \int_0^1 X^{\delta-1}(1-X)^\delta Q_l(1-2X)F_{rs}(X)\,dX .
\]
负号来自 \(n\cdot m=2X-1\)。只需将 \(J_l\) 乘上节张量对 l 求和。作为解析定义，可先在充分大实 h、角核用半径小于 1 的 Poisson 因子后求和，再取 Abel 极限并作维数延拓。实收敛维数可先 截去 \(A,B,X\) 的小邻域，用球谐完备性。去邻域时任两奇面可用独立相对方向作坐标，三面同时相交要求 \(T=1\)，固定 \(T\le z<1\) 时不发生。Poisson 平滑也可由正性控制，因条件于两条相对距离中的一条后，另一条有归一 Beta 径向测度。球面公式在非整数 h 用相同 Jacobi 测度与递推延拓。

将 \(Q_l(1-2X)\) 展为 \((1-X)^k\) 的多项式，每个幂对应
\[
 \mathrm B(\delta,h+k)\mathrm B(\alpha,\beta)
 {}_3F_2(\alpha,\beta,h+k;\alpha+\beta,\delta+h+k;1).
\]
实现为避免高阶多项式消去，直接减掉 \(F=-\ln X+K+O(X\ln X)\)，\(K=2\psi(1)-\psi(\alpha)-\psi(\beta)\)。解析加回项由
\[
 (K-\partial_s)\left[\mathrm B(s,h)\frac{(h-s)_l}{(h+s)_l}\right]_{s=\delta}
\]
给出。余量在 \(X<0.45\) 用零平衡对数级数，其余用 \(1-X\) 级数。取至 92 阶。Gegenbauer 矩均在同一阶数的 Gauss 网格上计算。

按四个外幂合并后，记 \(P(a,b,c,S;T,\delta)\) 为上式已乘 \(\delta^4\) 的全部张量和。写 \(M=1-z+zS, L=1-S,H=M+zLv,T=zS/M,a=Lv,b=LM(1-v)/H,c=zL^2v(1-v)/H\)。定义
\[
 f(S)=\frac{L^{4h-1}}M\int_0^1\frac{[v(1-v)]^{2h-1}P}{H^{2h}(S+a)(S+b)}dv .
\]
对外幂 \(a^i b^j c^k S^l\)，v 积分也可取为
\[
 \frac{L^{i+j+2k} z^k S^{l-1}}{M^{2h+k}}
 \mathrm B(I,J) F_D^{(3)}(I;2h+j+k-1,1,1;I+J;-zL/M,-L/S,(1-z)L/M)
\]
其中 \(I=2h+i+k,J=2h+j+k\)，直接来自 \(S+b=[M-(1-z)Lv]/H\)。数值时保留 v 求积，避免此表示在 S=0 的表观极点。最终该块为
\[
 \frac{\mathcal N_5[z(1-z)]^\delta}{2\mathrm B(h,h)\delta^5}
 \left[\frac{f(0)}2+\delta\int_0^1 S^{2\delta-1}(f(S)-f(0))dS\right].
\]
先作端点差分再延拓。各外幂在 S=0 时的两端 v 次数至少 \(2h-2\)，且无 S 幂的非零项均含 ab。因此零邻域内差分具有正的 Hölder 阶。

## 4. 四极点的独立解析核对

一次 \(1/A\) 或 \(1/B\) 产生 \(1/\delta\)，而 \(F_{rs}\) 固定 X 的留数为 \(L_{rs}=([r=0]+[s=0])/2\)，积分 \(F_{rs}/X\) 的二极点为 \(1+L_{rs}\)。由于上文的三面分离，角部分至多三极，总结果至多四极。四极点仅需 S=0、T=0。两角共线的取值与系数如下。

|奇面|A,B,C,D|系数|
|---|---|---|
|A=B=0|0,0,0,0|\(L_{rs}\)|
|A=X=0|0,1,1,0|\(1+L_{rs}\)|
|B=X=0|1,0,0,1|\(1+L_{rs}\)|

直接代入全分子，三项分别为 \(-3/8,-3/16,-3/16\) 乘 \(abc(a+b+c)\)，此时 \(a+b+c=1\)。得到
\[
 \boxed{[\epsilon^{-4}]\,C_{E,01}^{FFA}
 =-\frac{3z}{16(1-z)}\int_0^1\frac{v^2(1-v)^2}{(1-z+zv)^3}\,dv
 =-\frac{z}{160(1-z)}{}_2F_1(3,3;6;z)} .
\]
[回归](../tests/v10ell_test.py) 逐项有理检验，九角与独立数值提取最大差除以 \(1+|值|\) 为 \(5.52\,10^{-10}\) 以内。

## 5. 计算边界

[九角](../results/v10ellangle.json) 含诊断列负五次，再列负四次至常数。中心角五个实际系数为
\((-0.016370020919,-0.1726949641,-0.9285857002,-3.47878270,-10.2643504)\)。[程序](../src/v10ellangle.py) 在两组复圆半径 0.079、0.094 上分别用 24、28 点离散 Cauchy 提取，S、v 网格分别为 38×64 与 56×96。用宽度 \(\lceil\pi/\sqrt{1-z}\rceil\) 的离散均匀核卷积 20 或 26 次，对其尾累积作谐波窗，开头保留两个宽度的原始系数。截到 l=n 时径向网格为 \(2n+70\)。两组的九角最大缩放差 \(2.16\,10^{-8}\)。这个窗用来控制高阶谐波振荡，不是 EEC 角窗。尚未建立有限阶窗和维数延拓互换的严格截断界，负三次以下报告数值结果。

[独立验证](../src/v10ellcheck.py) 用原始迹再求分子并走第八轮的 Gram 坐标直接积八维。在 \(h=2.5\) 取 \(z=0.29,0.50,0.78\)，[16 份 Sobol 样本](../results/v10ellcheck.json) 各 16384 点，种子 613 至 628，三个角差值绝对值分别为副本均值经验尺度的 0.52、0.87、0.84 倍。检验收敛维数下的整体投影，不能单独验证四维常数项。

~~~bash
python src/v10ell.py
python -c 'import v10ellangle as a; a.table()'
python src/v10ellcheck.py
python tests/v10ell_test.py
~~~

下一步应将带其它混合质量的行在第一步就分为球面链、单轴、双轴核，优先对含剩余总动量的质量按同一径向表合并。分母含非恒定方向和时不能直接套用此处的单条球谐链。
