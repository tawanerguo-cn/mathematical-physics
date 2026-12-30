# 裸四粒子喷注中两个角分母相交于同一未测量腿的部分

[精确系数表](../results/v20jtri_total.json) 给出 \(K_{3q;4}\) 中 \(I=(13,15^{n-1})\)、\(n=2,3\) 的以下分量。采用 [小角切口的归一](v20k2.md)，耦合为 \(\alpha_s/(4\pi)\)，\(h=1+b,\ b=-\epsilon,\ F=C_F,\ A=C_A,\ f=T_Fn_f\)。每行的 p 为 [四体树展开](../src/v20jet4.py) 中负角幂所在位置，下标从零开始，顺序是 \(02,03,12,13,23\)。对 \(c=0,1,2\)，取 \(p=(1,3)\) 的 1211 行和 \(p=(0,2)\) 的 759 行。对 \(c=4\)，只取 \(p=(1,3)\) 的 69 行。所有这些行均已计入外部分母 J。

|c|颜色|行数|首非零项|
|---:|---|---:|---:|
|0|\(F^3\)|314|\(-1/(9\epsilon^3)\)|
|1|\(F^2 A\)|734|\(5/(3\epsilon^4)\)|
|2|\(F A^2\)|922|\(-5/(6\epsilon^4)\)|
|4|\(F A f\)|69|\(-26/(9\epsilon^3)\)|

表中 powers 为 \(-5,\ldots,1\)，total 各色的 epsilon 是所需系数。inputs 按 c、I、p、J 记源组号及行数。by_group_b 用 b 展开，组 125 已并入 119。不同角图会共用组号，合并时应按完整的 c、I、p、J 去重。作为例子，69 行的和为
\[
\begin{aligned}
K^{FAf}={}&-\frac{26}{9\epsilon^3}
+\frac{-109069/2160+4\pi^2/9}{\epsilon^2}
+\frac{-73287211/129600+56\zeta_3/3+715\pi^2/54}{\epsilon}\\
&-\frac{14061815983}{2592000}-\frac{59\pi^4}{45}+\frac{1858\zeta_3}{9}+\frac{6426679\pi^2}{25920}\\
&+\epsilon\left(-\frac{7575334764197}{155520000}-\frac{79381\pi^4}{1296}
-\frac{506\pi^2\zeta_3}{3}-296\zeta_5+\frac{3773603\zeta_3}{432}+\frac{1508308187\pi^2}{518400}\right)
+O(\epsilon^2).
\end{aligned}
\]

## 能量换元和两个横向积分

固定探测器 \(p_0=0,p_1=\hat e,\hat e^2=1\)，对 \(p=(0,2)\) 的行先交换腿 2、3 及相应的能量与角幂。以下 \(\xi_i\) 是交换后的能量，\(X_i\) 为源表中对应幂。令
\[
Q=\sum_{i<j}\xi_i\xi_jD_{ij},\qquad S_{023}=\sum_{i<j\in\{0,2,3\}}\xi_i\xi_jD_{ij},\qquad D_{ij}=|p_i-p_j|^2.
\]
按 [簇 13 合并公式](v20jetF13.md) 写
\[
 \frac1{S_{023}Q^{n-1}}=(n-1)\int_0^\infty\frac{du}{(Q+uS_{023})^n},\quad
 w=\frac1{1+u},\quad
 (\xi_0,\xi_1,\xi_2,\xi_3)\ \propto\ (vx,vy/w,1-v,vr),\qquad x+y+r=1 .
\]
未除总和时 \(Q+u S_{023}=Q(vx,vy,1-v,vr)/w\)。因 \(\sum X_i=2n+|J|-5\)，总和的齐次因子为 \((1-vy+vy/w)^{-5-8b}\)。记 \(z=vy,\ Q_0=1-z,\ m=3+X_1-n\)。若 J 中的分母均不含腿 1，则 w 的积分乘 b 后为
\[
 W_m=b\int_0^1\frac{w^{3+6b-m}}{(z+Q_0w)^{5+8b}}dw .
\]
[递推](../src/v20jetF13.py) 将其化到 \(1,T\)，其中
\[
 T=\frac16{}_2F_1(8b,1;1+6b;1-z),\qquad
 dT/b=(-1-2T)d\log z+(1-6T)d\log Q_0 .
\]

现在令 \(p=p_3,\ D=p^2,\ E=(p-\hat e)^2,\ C=y\hat e+rp,\ S=xy+xrD+yrE\)。有
\[
 Q(vx,vy,1-v,vr)=v[S+(1-v)|p_2-C|^2].
\]
两个角分母均在 p 上。因此可先对 \(p_2-C\) 作各向同性积分。若分子有 \(D_{2i}\)，则对应的零次和一次半径平方系数为 \((V_i,1)\)，其中 \(V_i=|C-p_i|^2=\sum_{j=0,1,3}x_jD_{ij}-S,\ (x_0,x_1,x_3)=(x,y,r)\)。两个分子 \(D_{2i}D_{2j}\) 的系数为
\[
 (V_iV_j,\ (1+1/h)(V_i+V_j)-D_{ij}/h,\ 1).
\]
每个 \(|p_2-C|^{2l}\) 给
\[
 v^{-n}(1-v)^{-h-l}\frac{\Gamma(h+l)\Gamma(n-h-l)}{\Gamma(n)} S^{h+l-n}.
\]
经此步，余下的能量权为
\[
 v^{6b+2+n+|J|-X_2}(1-v)^{b+X_2-l}
 x^{2+X_0+2b}y^{2+X_1+2b}r^{1+X_3+2b}
\]
再除以未归一化能量上的各 J 分母。第二个横向积分只出现 \(D^dE^e S^{b-k}\)，直接用 [两角边的四个基函数](v20jbeam.md) 及其微分方程。四个基函数已含 \((xyr)^{2b}\)，公因子为 \(\Gamma(h)\Gamma(1-2b)/(b\Gamma(1-b))\)。

合计四次对数积分 \(w,v,r,y\) 各带 b，采用 \((n-1)/\Gamma(n)=1\)，最后乘
\[
 \frac{8e^{-3\gamma_E b}\Gamma(1-2b)}{b^6\Gamma(1+b)}
 \frac{(h)_l}{h}\times
 \begin{cases}
 (b,-1)_l,&n=2,\\
 (b(1-b),b,-1)_l,&n=3 .
 \end{cases}
\]
这里最后两组括号按从 0 起的 l 取分量，仅第一项 \((h)_l\) 是升阶乘。约化至最后一维时有理权至少带一个 b，可按 \(b^{-5}\) 提出后只保留到权六。[FAf 程序](../src/v20jtri.py) 利用源行的显式 b 幂提前约去这一个 b。[前三色](../src/v20jtri_main.py) 在分部积分结束后检验并约去。

## 含腿 1 的能量分母

[外部线程序](../src/v20jtri_move.py) 中的下标 6、7 沿用交换前的掩码，定义
\[
 B_6=\xi_1+\xi_3,\quad B_7=B_6+\xi_0,\quad B_{14}=B_6+\xi_2
\]
并按未归一化的能量计算。组 119 与 125 的分子逐项满足 \(N_{119}=\xi_2 N_{125}\)，故
\[
 \frac{N_{119}}{B_6 B_{14}}+\frac{N_{125}}{B_{14}}=\frac{N_{125}}{B_6}.
\]
组 118 用 \(1/(B_6B_7)=(1/B_6-1/B_7)/\xi_0\)。于是只需再处理一条额外分母 \(z/w+Q_0-a\)，其中 \(a_6=1-v(1-x),\ a_7=1-v\)。

取 \(q=w/(z+Q_0 w)\)，\(\mathcal B=z^{-2b}q^{6b}(1-Q_0q)^{2b}\)。额外分母将 \(W_m\) 换成
\[
 z^{-1-m} b\int_0^1\frac{\mathcal B q^{4-m}(1-Q_0q)^m}{1-aq}dq .
\]
由 \(\partial_q[\mathcal Bq^{i-1}(1-Q_0q)]\) 的积分得到
\[
 U_i=b\int_0^1\mathcal B q^{i-1}dq,\quad
 U_0=(1+2T)/8,\qquad U_i=\frac{(6b+i-1)U_{i-1}-bz}{Q_0(i+8b)}\quad(i\ge1).
\]
再作多项式除法，只多出一个函数
\[
 R=-4ba\int_0^1\frac{\mathcal B}{1-aq}dq,\qquad R\big|_{a=Q_0}=(1-6T)/2 .
\]
对积分核微分并用 q 的总导数消掉二次极点，得
\[
\begin{aligned}
dR/b={}&(3+6T)d\log v+(1-6T)d\log Q_0-8R\,d\log a-2R\,d\log y\\
 &+(-1+6T+2R)d\log\chi+4\,[J=6]\,d\log(1-x),\\
 \chi={}&r\quad(J=6),\qquad \chi=1-y\quad(J=7).
\end{aligned}
\]
因此 \(v^{6b}(1-v)^b(1,T,R)^t\) 的 v 极点仍为 \(0,1,1/y,1/(1-x)\)。无额外能量分母时去掉 R。每个极点用 \(b\,dv/(v-v_i)\) 取积分，随后与四个角函数作张量积。r 的极点为 \(0,1-y,1,-y\)。再对 r 同样取四个矩，剩下 y 的 \(0,1,-1\) 系统，维数为 \(2\times4\times4\times4=128\) 或 \(3\times4\times4\times4=192\)。高阶极点和多项式用总导数递降，[稀疏版本](../src/v20jtri_sparse.py) 以有理行向量作用于余式矩阵。

## 端点及最后一次分部积分

[边界程序](../src/v20jtri_exact.py) 从 \(y\to1\) 展开，令 \(r=\lambda(1-y)\)。先看 v 保持有限时的 \(1,T\) 子系统，其两个余式为
\[
 M_0=6I+\begin{pmatrix}0&0\\-1&-2\end{pmatrix},\qquad
 M_1=I+\begin{pmatrix}0&0\\1&-6\end{pmatrix}.
\]
由 T 的不完全 Beta 表达式，v 在 0 端的两个首项为
\[
 v^{6b}\binom{1}{-1/2}
 +v^{4b}\frac{2\Gamma(1+6b)\Gamma(1+2b)}{3\Gamma(1+8b)}
 \binom01.
\]
按两字母迭代积分求 \(J_0=b\int_0^1 dv\,v^{6b-1}(1-v)^b(1,T)^t\)，另三个矩都等于 \(-M_1^{-1}M_0J_0\)。在 \(1-v\sim1-y\) 的区域，第三、四个极点接近积分上端。在 \(\lambda=0\) 其额外贡献为
\[
 (1-y)^b\Gamma(1+b)\Gamma(1-b)
 (0,0,\ 0,0,\ 1,1/6,\ 1,1/6)^t .
\]
这来自 \(b\int_0^\infty u^b/(1+u)\,du=-\Gamma(1+b)\Gamma(1-b)\) 的延拓及 \(v-v_i<0\)。含 R 的系统在每对分量 \((c,d)\) 后补 \((c-6d)/2\)，因为有限区域 \(a=Q_0\) 而第二个区域 \(R\to0\)。

角系统另带 \((1-y)^{5b}\)。在 \(\lambda=0\) 的首项为
\[
 \lambda^b(1,1,1,0)^t+
 \lambda^{2b}\frac{2\Gamma(1+b)^2\Gamma(1-b)^2}{\Gamma(1+2b)\Gamma(1-2b)}(0,0,0,1)^t .
\]
与上述两个 v 的区域分别作张量积，在 \(\lambda\) 上按 r 的 0 与 \(1-y\) 两个余式完成积分。其余两项因区间收缩而为零。由此可求 y 在 1 端的边界列 \(C_\rho,\ \rho=5,6\)。代码逐阶检查 \(A_1C_\rho=\rho C_\rho\)，其中 \(A_1\) 是 y 在 1 端的余式。随后沿 \(1\to0\) 正规化迭代积分，用 [Euler 和](../src/moments_euler.py) 作精确化简。

最后一维的零端余式 \(A_0\) 有半单零特征值。设 \(P_0\) 为其零特征投影，\(H_0\) 为传输至 y 在 0 端的正规化边界。先给被积列乘 \(y^{b\delta}\)，则零端对数矩含 \(P_0H_0/\delta\)。有理分部积分时将 \(A_0\) 改为 \(A_0+\delta I\)，同时传递所有有理系数的一阶导数。对每个物理组，程序检查未求导的零端系数行 \(L(0)\) 满足 \(L(0)P_0=0\)，并把 \(L'(0)P_0H_0\) 加回。非零特征空间上的端点原函数用 \((A_0+P_0)^{-1}-P_0\) 求解，逐阶检验三个矩满足的总导数等式。该导数修正在 [FAf 的记录](../results/v20jtri_delta.json) 单列，前三色的行表以字母编号 3 标注。

## 独立核验和复算

- 对另取的 65 行无负角幂输入，改用 [正交坐标](../src/v20jetF13_orth.py) 积分，[三组共 21 个系数](../results/v20jtri_cross.json) 均精确相同。对 \(n=3\) 只带 \(D_{13}^{-1}\) 的 28 行，另用 [完整质量的 Wick 收缩及 Jacobi 坐标](../src/v20jetF13_red.py)，[七个系数](../results/v20jtri_single.json) 也一致。这两批核验行均不计入 2039 行。
- 对色 0、1、2 的组 111，分别乘 \(B_6/B_6\) 与 \(B_7/B_7\)，将所有 240 行由 128 维系统改用两个不同的 192 维系统积分。插入后的 \(m=-1\) 行先用 \(q/[(1-Q_0q)(1-aq)]=[1/(1-Q_0q)-1/(1-aq)]/(Q_0-a)\)。[两次的 42 个系数差](../results/v20jtri_insert.json) 均为零。两次共享横向角积分基。
- [独立数值积分](../src/v20jtri_num.py) 对 \(D^{-1}E^{-1}S^{b-k}\) 先合并三个分母。把 S 写成 \(r(x+y)[(p-y\hat e/(x+y))^2+\mu^2]\)，以 \(\alpha,\beta\) 分别为 S、E 的 Feynman 参数。固定 \(u=\beta+\alpha y/(x+y)\) 后，质量项为 \(u(1-u)+\alpha\mu^2\)，故 \(\alpha\) 积分是一个 Gauss 函数，u 在 \(y/(x+y)\) 两侧分别求积。以 \(k=0\) 固定第四个基函数，再用 \(k=1,2\) 检查有理约化。另直接对 w 积分，比较无额外分母以及 \(B_6,B_7\) 两种插入。[三个内点](../results/v20jtri_num.json) 的角积分最大相对差为 \(1.7\times10^{-15}\) 以内，w 核最大 \(|\Delta|/(1+|\mathrm{ref}|)\) 小于 \(4.8\times10^{-11}\)。这些检查没有将 2039 行再由另一套完整积分器全部重算。

按项目约定把 build/lib 和 src 加入 PYTHONPATH，限制 BLAS 至单线程，依次运行

~~~powershell
python src/v20jtri.py
python src/v20jtri_exact.py
python src/v20jtri_main.py
python src/v20jtri_move.py
python src/v20jtri_total.py
python src/v20jtri_cross.py
python src/v20jtri_single.py
python src/v20jtri_insert.py
python src/v20jtri_num.py
python tests/v20jtri_test.py
~~~


## 作为能量分部积分的子表

[能量恒等式](../src/v20jetF13_energy.py) 将 \(p=(0,1,2),J=(6,)\) 的另一批原始行转成若干后继图。[本子表](../results/v20jtri_energy.json) 只取交换腿 2、3 后的 \(p=(1,3),J=(10,)\) 两支。此时 \(J=10\) 是 \(\xi_1+\xi_3\)，正是上文的 \(B_6\)。两支的有理分子逐行相同，每支三色各 60、107、135 行。直接由 Feynman 参数公式有
\[
 \frac1{S_{023} Q^2}+\frac1{S_{023}^2 Q}
 =2\int_0^\infty\frac{(1+u)\,du}{[Q+uS_{023}]^3}.
\]
因 \(1+u=1/w\)，合并结果只需取 \(n=3\) 并将 m 增加 1。[计算入口](../src/v20jtri_energy.py) 同时保留两支的单独投影，分别按 \(W_m\) 与 \(W_{m+1}-W_m\) 计算。三色共 21 个系数与合并投影完全一致，两种方案共用 192 维传输。执行 python src/v20jtri_energy.py 可复算。表中 colors 下各色的 b 字典包含因子 \((1+4b)(2+4b)(3+4b)\) 及分部积分的负号，须与其他后继图合并后一起除去公共因子。此结果未计入本页开头的 2039 行，应仅在原始三角图分部积分时使用一次。

