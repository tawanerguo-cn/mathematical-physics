# \(C_F^2 T_F n_f\) 一圈三重共线切割的解析常数

这里严守[裸 RV 正向系数](v20rvjet.md)的约定。以 \(b=-\epsilon\)，\(A_{3,\mathrm{RV}}\) 表示 Born 归一化、\(\alpha_s/(2\pi)\) 展开中 \(z^{-1+3b}\) 的系数。令 \(K=16 A_{3,\mathrm{RV}}\big|_{b=-\epsilon}\)，并在下式中提出颜色 \(C_F^2 T_F n_f\)。从四体一圈迹投影所得的全部 17 族给出
\[
\begin{aligned}
 K={}&\frac{92}{15\epsilon^3}
 +\frac{46771}{450\epsilon^2}
 +\frac{1}{\epsilon}\left(\frac{13102006}{10125}-\frac{1087\pi^2}{27}
                   +\frac{128}{3}\zeta_3\right)\\
 &+\frac{5826176009}{405000}-\frac{713153\pi^2}{1080}
 -\frac{96404}{45}\zeta_3+\frac{1688\pi^4}{135}\\
 &+\epsilon\left(\frac{3727247902489}{24300000}
 -\frac{47406032\pi^2}{6075}-\frac{54839047}{1350}\zeta_3
 -\frac{314939\pi^4}{16200}
 +\frac{15616}{3}\zeta_5+\frac{6688\pi^2}{9}\zeta_3\right)+O(\epsilon^2).
\end{aligned}
\]
因此一次项为 \(39858.2265298560988093421640445115690221307825\ldots\)。[结果表](../results/v20rvjet_exact_FFf.json) 同时给出 b 与 \(\epsilon\) 约定，以及剔除已有 PS_virtual、SS_virtual 后的余项。单独抽出 \(N=(0,1,3)\)，逐阶符号相减，所得正是此前这两项之和。剔除它们后，三极点为零，双极点为 \(97/18\)，一次项为
\[
 \frac{58239622519}{648000}-\frac{1984628611\pi^2}{486000}
 -\frac{41212273}{1350}\zeta_3-\frac{550636\pi^4}{2025}
 +\frac{15616}{3}\zeta_5+\frac{6688\pi^2}{9}\zeta_3 .
\]
以上各式由有理系数和多重 ζ 值逐阶运算得到，没有用常数拟合。它们覆盖三圈正向接触中的一个切割与一个颜色，仍须与其他切割合并。

## 1. 改用互斥分组

本计算重新从 [624 族张量表](../results/v20rvjet_region.jsonl.gz) 读取 FFf 的全部输入，对每个族的三个测量对都直接用 \(P,v\) 坐标积分。沿用前文 \(t=1-P,\ u=1-v,\ \rho=1-tu,\ r=t(1-u)/(1-tu)\)。本表每个结果都已包含此前 isolated 和 connected 两部分。

|精确子表|族数|积分特征|与有限 b 直接计算的最大绝对差，按 A|
|---|---:|---|---:|
|[line](../results/v20rvjet_exact_line.json)|7|单内边、整体泡图或 \(\Lambda=\alpha_0\)|\(1.0\times10^{-19}\)|
|[rotate](../results/v20rvjet_exact_rotate.json)|4|无 eikonal 的双质量三角|\(2.2\times10^{-19}\)|
|[mixed](../results/v20rvjet_exact_mixed.json)|4|交叉内边的泡图|\(1.2\times10^{-23}\)|
|[eik](../results/v20rvjet_exact_eik.json)|2|含 \(\Lambda=\alpha_0+r\alpha_1\) 的双质量三角|\(2.8\times10^{-15}\)|

四行求和即为完整 FFf。另加旧的 split、isolated 或 PS_virtual、SS_virtual 都会重复计数。有限 b 算法采用非正则基、复圆与半区间矩递推，未将这些近似值送进符号运算。两条途径对 K 的最大绝对差为 \(4.07\times10^{-14}\)，这一数值只衡量交叉核验的一致性。

## 2. 从双质量三角得到常系数对数系统

最难的两族有 \(N=(0,3,7,15)\)。在前文记号中 \(a=A_0-b,\ s=l+m-a\)，角核需乘以
\[
 \int_0^1 d\lambda\,\lambda^{l-1}(1-\lambda)^{m-1}
 (1-t\lambda)^{-a}H_{s-a,a}(r\lambda),\qquad
 H_{c,d}(z)=c z^{-d}(1-z)^{-c} B_{1-z}(c,d).
\]
此处 \(B_x\) 是不完全 Beta 函数。所有 \(c,d\) 都是 \(2b,-b\) 的整数位移。由分部积分得到两条有理递推
\[
 H_{c+1,d}=\frac{c+1}{(c+d)(1-z)}(H_{c,d}-1),
 \qquad
 H_{c,d+1}=\frac{dH_{c,d}+c}{(c+d)z}.
\]
记 \(H_*=H_{2b,-b}\)。向量 \((H_*,1)^T\) 的两个留数矩阵为
\[
 bC=b\begin{pmatrix}1&-2\\0&0\end{pmatrix},\qquad
 bD=b\begin{pmatrix}-2&2\\0&0\end{pmatrix}.
\]
引入 \(g=(1-t\lambda)^b(H_*(r\lambda),1)^T\)。关于 \(\lambda\) 的三个根 \(q_0,q_2,q_3\) 分别为 \(0,1/t,1/r\)，相应的留数除以 b 后为 \(R_0=C,R_2=I,R_3=D\)。令
\(Y_i=b\int_0^1g\,d\lambda/(\lambda-q_i)\)。这里 \(Y_0\) 只通过 \(C Y_0\) 出现，因 \(H_*-2\) 的正则常数项为零而可延拓。
\[
 CY_0=g(1)-g(0)-Y_2-DY_3,\qquad g(0)=(2,1)^T.
\]
对于 \(M_n=\int_0^1\lambda^ng\,d\lambda\)，将 \(\partial_\lambda(\lambda^{n+1}g)\) 积分可得
\[
 [(n+1)I+b(C+I+D)]M_n
 =g(1)-\sum_{i=2,3}R_i\left(q_i^{n+1}Y_i+
 b\sum_{j=1}^n q_i^j M_{n-j}\right).
\]
只剩简单极点和至多一个二重极点。后者由 \(\partial_\lambda[g/(1-r\lambda)]\) 积分化简。具体有理运算见 [lambda](../src/v20rvjet_lambda.py)。

这里端点不全为零，在参数微分时必须保留两项边界。对 \(i=2,3\) 有
\[
\begin{aligned}
 dY_i={}&b[I\,d\log t+(C+D)d\log r]Y_i
 +b\sum_{j\ne i} R_j(Y_i-Y_j)d\log(q_i-q_j)\\
 &+b\,g(1)d\log(1-q_i)-b\,g(0)d\log(-q_i).
\end{aligned}
\]
取基 \(1,g_2(1),g_1(1),Y_{2,1},Y_{3,1},Y_{3,2}\)，便得到 \(b\,d\log\) 形式，字母只有 \(t,1-t,u,1-u,1-tu\)。[六分量实现](../src/v20rvjet_can.py) 保留 \(Y_3\) 两个分量，便于显式处理二重极点。因 \(H_*(z)=2+2bB(2b,-b)z^b+\cdots\)，在 \(t\to0\) 再 \(u\to0\) 的切向基点，初值为
\[
 \left(1,1,2-\frac{\Gamma(1+2b)\Gamma(1-b)}{\Gamma(1+b)},0,0,0\right)^T .
\]
常数支和 \(t^b\) 支都在这个初值内。无 eikonal 的四个三角只需展开 \(\lambda^{l-1}(1-\lambda)^{m-1}\)，再积 \((1-t\lambda)^{b-A_0}\)，所得基降为 \(1,(1-t)^b\)。

## 3. 三分量角系统及整数位移

一般的单个 Gauss 函数用参数递推回到 \({}_2F_1(-3b,3b;1+b;u)\)。取第二分量为 \(\theta G/b\)，其中 \(\theta=u\,d/du\)，两处留数都正比于 b。

交叉泡图还需要前文的球面矩 \(\mathcal Y_a=\langle w^a T^p(1-T)^q\rangle\)，平均包括 \([w(1-w)]^b dw\)，且这里的相对角变量为 u，已将 T 与 \(1-T\) 对换。令
\(k=1+a+2b+p+q\)，取
\[
 Y=\mathcal Y_a,\qquad V=\frac{a+b}{k}\mathcal Y_{a-1},\qquad
 S=(1-u)\theta Y/a+u(Y-V).
\]
前文的三行球面方程变为
\[
 d\begin{pmatrix}Y\\ S\\ V\end{pmatrix}=
 \left[
 \begin{pmatrix}0&a&0\\0&-b&0\\-a-b&2(a+b)&a+b+p\end{pmatrix}d\log u+
 \begin{pmatrix}a&-a&-a\\0&a+b&-q\\a+b&-2(a+b)&q-a-b\end{pmatrix}d\log(1-u)
 \right]\begin{pmatrix}Y\\ S\\ V\end{pmatrix}.
\]
\(a=0\) 时，上式按解析延拓理解。对含 \(p-1\) 的矩改用
\[
 Z=\frac{(p-a)Y+aS+aV}{p},\qquad
 \mathcal Y_a(p-1,q)=\frac{k}{b+p}Z .
\]
在这个基下 \(p=0\) 的极限存在，可以在变换连接和边界之后直接代入。其余位移由
\[
 \mathcal Y_a(p+1,q)=\frac{(a+b+p+1)Y-aS-auV}{k+1},\qquad
 \mathcal Y_a(p,q+1)=Y-\mathcal Y_a(p+1,q)
\]
及球面拉普拉斯关系推得。实际矩阵写在 [cont](../src/v20rvjet_cont.py)。整数位移去掉后，每个 \(a,p,q\) 都是 b 的整数倍，因而得到常系数对数系统。初值的非整数支沿用前文碰撞系数，显式 Gamma 商见 [spin_initial](../src/v20rvjet_period.py)。

## 4. 逐层 Euler 分部积分和端点值

将有理函数部分提出，令余下向量满足
\[
 dF=b[D\,d\log t+H\,d\log(1-t)+U_0\,d\log u+
 U_1\,d\log(1-u)+U_2\,d\log(1-tu)]F .
\]
三根 \(r_i=0,1,1/t\) 上用 \(W_i=b\int F\,du/(u-r_i)\)。先分式分解，再对 \((u-r_i)^{n+1}F\) 分部积分。除 \(n=-1\) 外，约化只须反演
\[
 (n+1)I+bU_i\quad(n<-1),\qquad
 (n+1)I+b\sum_jU_j\quad(n\ge0).
\]
这两个逆矩阵都在 \(b=0\) 正则，故可在有理截断级数中计算。若 \(U_2\) 可逆，用 \(\sum U_iW_i=0\) 消去 \(W_2\)。对 \((W_0,W_1)\)，t 方程的两个留数除以 b 后是
\[
 A=\begin{pmatrix}D-U_0&-U_1\\-U_0&D-U_1\end{pmatrix},
 \qquad
 B=\begin{pmatrix}H&0\\U_0&H+U_1+U_2\end{pmatrix}.
\]
无质量横向泡图的纯能量矩有 \(U_2=0\)，改用 \((W_0,W_2)\) 即可。t 的有理权再按同样的规则约化。两族最难的积分在数值算法中为十维和二十维，此处因多保留一个 \(\lambda\) 分量，得到十二维和二十四维。[有理 IBP 实现](../src/v20rvjet_ibp.py) 先展开带有极点的有理系数，再按非负次数的矩阵相乘。

最后，对于任一系统 \(dF=b(A\,d\log x+B\,d\log(1-x))F\)，记 \(A_0=A,\ A_1=B\)，\(c_0,c_1\) 是两端的切向基点常数。令 \(G(w)\) 为从 0 到 1 的正则化迭代积分，采用 \(dx/(x-a)\) 记号。取 \(A_w=A_{w_1}\cdots A_{w_n}\)，有
\[
\begin{aligned}
 c_1&=\sum_w b^{|w|}G(w)A_w c_0 ,\\
 b\int_0^1 F\,dx/x&=A^\#c_0+\sum_w b^{1+|w|}G(0w)A_w c_0,\\
 b\int_0^1 F\,dx/(x-1)&=-B^\#c_1+\sum_w b^{1+|w|}G(1w)A_w c_0.
\end{aligned}
\]
这里 \(\#\) 表示在非零广义特征子空间上求逆。在每一阶验证 \(c_0,c_1\) 对应的零特征投影为零，并验证两个矩满足积分总导数关系。MZV 使用 [正字母 shuffle、stuffle 与对偶约化](../src/v20jetpair_exact.py)。两层积分各带一个 \(1/b\)，代码逐项检查显式有理因子的最低次数不小于 −3。故保留至权六足以确定到 \(b^1\)，无须猜测最终答案的权或常数基。

## 5. 复算

在 eec_nnlo 目录中运行，输入为现有的 v20rvjet_region.jsonl.gz。第一步从张量数据生成四张精确子表，第二步合并并和有限 b 数值核对，第三步独立重算子表、对照已有顶角闭式、验证五字母连接平坦性，并用直接数值积分检查六组 \(\lambda\) 参数。

~~~powershell
$env:PYTHONPATH="$PWD\build\lib;$PWD\src"
$env:OPENBLAS_NUM_THREADS='1'
python src/v20rvjet_exact.py
python src/v20rvjet_join.py
python tests/v20rvjet_exact_test.py --recompute
~~~
