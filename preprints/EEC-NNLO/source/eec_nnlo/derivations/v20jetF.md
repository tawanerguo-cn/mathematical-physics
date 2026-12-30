# 四粒子夸克喷注中完整质量分母的两种味数颜色

本节计算 \(K_{3q;4}\) 中内部分母掩码 \(I=(15)\) 或 \(I=(15,15)\) 的 **全部 FFf 和 FAf**。沿用 [两圈喷注约定](v20k2.md)，\(F=C_F,A=C_A,f=T_F n_f,\ b=-\epsilon,\ h=1+b\)，CDR，耦合为 \(\alpha_s/(4\pi)\)。尚未乘三圈端点匹配系数。计算不涉及 I 的其他取值或纯胶子颜色。

[原始行](../src/v20jet4.py) 从裸 RR 的一般维数矢量流迹直接作共线展开，已计入测量对和硬反冲腿。此处的 15 是全部四条共线腿构成的质量。约定 \(J\) 是含反冲腿的外部分母去除该腿后剩下的位掩码。

|分量|记录数|\([\epsilon^1]\)|
|---|---:|---:|
|FFf，\(I=(15)\)|546|−15497.9221037741|
|FFf，\(I=(15,15)\)|304|23.1634913190|
|FAf，\(I=(15)\)|192|21940.2544373436|
|FAf，\(I=(15,15)\)|0|0|

[FFf 各组表](../results/v20jetF.json) 在 combined 中逐一列出全部 \(I,J\)，n 表示内部分母重数；n=0、J=total 仅指上述两类的合计。列表的 epsilon 和 b 分别给出两种展开变量。FFf 合计为
\[
\begin{aligned}
 K^{FFf}_{3q;4}\big|_{15,15^2}={}&
 -\frac{68}{15\epsilon^3}-\frac{85337}{1350\epsilon^2}
 +\frac{1}{\epsilon}\left(-\frac{46392977}{81000}+\frac{43\pi^2}{5}\right)\\
 &-\frac{23755846417}{4860000}-\frac{4436\zeta_3}{15}+\frac{1282729\pi^2}{5400}\\
 &+\epsilon\left(-\frac{12092033671657}{291600000}
 -\frac{58969\pi^4}{600}+\frac{13961011\zeta_3}{1350}+\frac{759496609\pi^2}{324000}\right)
 +O(\epsilon^2).
\end{aligned}
\]
[逐行对照](../src/v20jetF_cross.py) 表明所有 FAf 非零记录的 \(J\) 只有 \((7)\)、\((13)\) 两种。对每个 b 次数和每个能量、角边幂次，它们都等于同一 \(I,J\) 下 FFf 的 \(-1/2\)。[FAf 表](../results/v20jetF_cross.json) 给出
\[
 [\epsilon^1]K^{FAf}_{3q;4}\big|_{15,15^2}=
 \frac{439964998343}{9112500}
 -\frac{45937157\pi^2}{20250}
 -\frac{202612\zeta_3}{25}
 +\frac{160489\pi^4}{2700}.
\]

## 从固定方向改为高斯平均

设 \(p_0=0,\ D_{ij}=|p_i-p_j|^2,\ Q=\sum_{i<j}x_i x_j D_{ij}\)，所有 \(x_i\) 正且和为一。行表中 D 的边序为 \(02,03,12,13,23\)。固定 \(D_{01}=1\) 后一个记录贡献 \(\mathbf x^X Q^{-n}\prod D_{ij}^{m_{ij}}/\prod_{j\in J}x_j^{\rm sum}\)，\(x_j^{\rm sum}=\sum_{i\in j}x_i\)。另有行权 \(v b^l\)。令
\[
 e=n-3h-\sum m_{ij}=d-3b.
\]
把 \(p_1\) 也放入 \(2h\) 维欧氏积分，用 \(\prod_{i=1}^3 d^{2h}p_i/\pi^h\) 及 \(e^{-Q}\) 权。固定 \(t=|p_1|^2\) 后再将所有坐标同时缩放，径向积分成为 \(\Gamma(n)Q^{-n}/\Gamma(h)\)，其中 \(D_{01}^e\) 正好补齐幂次。Q 的三维系数矩阵为 \(\mathrm{diag}(x_i)-x x^T\)，\(i=1,2,3\)，行列式为 \(\prod_{i=0}^3x_i\)。结合 [L=3 相空间](v20k2.md)，单行完整归一为
\[
 \frac{8 e^{-3\gamma_E b}v b^l}{h\Gamma(n)}
 \int_{\Delta_3} dx\,\frac{x_0x_1\prod x_i^{b+X_i}}
 {\prod_{j\in J} x_j^{\rm sum}}
 \left\langle D_{01}^e\prod D_{ij}^{m_{ij}}\right\rangle_Q .
\]
这里 \(\Gamma(n)=1\)。归一高斯中两条有向边每个分量的协方差为
\((\mathbf e_i-\mathbf e_j)^T\mathrm{diag}(1/x)(\mathbf e_k-\mathbf e_l)/2\)。不交边因而独立。上述推导可以先给各幂独立的解析调节，在公共收敛域证明后延拓，避免要求所有拆开的高次幂在同一个实 b 下收敛。

## 正交的 434 条记录

[角投影](../src/v20jetF.py) 取 \(q=x_0+x_1,\ y=x_1/q,\ t=x_3/(1-q)\)。选 \(p_0-p_1,p_2-p_3\) 和两组加权中心的差作为三支独立向量，其双倍单分量方差分别是
\[
 C_{01}=q/(x_0x_1),\quad C_{23}=(1-q)/(x_2x_3),\quad R=1/[q(1-q)].
\]
将 \(D_{01}^eD_{23}^m\) 吸收到径向权，产生 \(C_{01}^e C_{23}^m (h)_e(h)_m\)，余下三支向量的 Gamma 形状变为 \(\alpha=(h+e,h+m,h)\)。其它边全部是分子，次数之和最多二。若两支线性组合的系数为 \(l_i,r_i\)，依次记 \(U_i=C_i l_i^2,\ V_i=C_i r_i^2,\ W_i=C_i l_i r_i\)。其平方模乘积的平均为
\[
 \sum_{ij}U_i V_j\alpha_i(\alpha_j+\delta_{ij})
 +\frac2h\sum_{i<j}W_i W_j\alpha_i\alpha_j .
\]
这包括重复的平方模。所有能量积分变为三个 Beta 函数，或者一个 Beta 函数乘
\[
 B(a,w)B(d,t)\,{}_3F_2(1,a,d;a+w,d+t;1),
\]
后者来自 \(1/(1-rs)\) 与两组 Beta 权。

[精确展开](../src/v20jetF_orth.py) 先展开整数幂。选择 \(a=1+\alpha b,\ w=\omega b\) 为内层的基本权，若有多余的 \(r^j\)，用
\(r^j/(1-rs)=s^{-j}[(1-rs)^{-1}-\sum_{k<j}(rs)^k]\)。
设 \(G(s)=(1-s){}_2F_1(1,a;a+w;s)\)，给 \((1,G)^T\) 乘 \(s^{\delta b}(1-s)^{\tau b}\) 得 Y，则
\[
 dY=b\left[
 \begin{pmatrix}\delta&0\\\alpha+\omega&\delta-\alpha-\omega\end{pmatrix}d\log s+
 \begin{pmatrix}\tau&0\\0&\tau+\omega\end{pmatrix}d\log(1-s)\right]Y .
\]
记留数为 \(M,H\)。设 \(I_j=b\int s^{j-1}Y\,ds\)，分部积分给
\([(j+1)I+b(M+H)]I_{j+1}=(jI+bM)I_j\)。
零次边界和 \((1-s)^{-1}\) 的积分按 [纯字母 0、1 迭代积分](../src/v20jetind_boundary.py) 求解。角度的两个 Gamma 比和三个能量积分最多产生五个极点，保留到权六即可得到一次项。

## 相交的 416 条记录

[标签置换](../src/v20jetF_ang.py) 后只有 \(D_{02}^{-p}D_{13}^{-r}\) 的幂可能为负，\(p,r=0,1,2\)，探测器边幂为 \(e=d-3b,\ d\in\{0,1,2\}\)。改用
\[
 q=x_0+x_2,\quad y=1-q,\quad A=y x_2/x_0,\quad B=q x_3/x_1,\quad
 (x_0,x_1,x_2,x_3)=
 \left(\frac{qy}{A+y},\frac{qy}{B+q},\frac{qA}{A+y},\frac{yB}{B+q}\right).
\]
相应 Jacobian 是 \(q^2 y^2/[(A+y)^2(B+q)^2]\)。两对的中心差双倍方差是 \(R=1/(qy)\)。两条不交边的双倍方差是 \(R(A+y)^2/A,\ R(B+q)^2/B\)。给它们加 Schwinger 参数，并在以探测器边为基准的方差中取两个剩余比值 \(0<u<A,0<v<B\)。例如对 \(02\)，设 \(s=\xi C_{02}/(1+\xi C_{02})\)，\(u=A(1-s)\)，其积分权成为
\[
 \frac{C_{02}^{-p}}{\Gamma(p)}
 A^{p-1-b}\,u^{b-p}(1-u/A)^{p-1}du .
\]
\(p=0\) 时直接取 \(u=A\)。其它边的双倍方差除以 R 后为 \(G_{ij}=1+a_i a_j u+c_i c_j v\)。\(01,03,21,23\) 的系数对分别为 \((1,1),(1,-q/B),(-y/A,1),(-y/A,-q/B)\)。记 \(O=01,\ Z=G_{OO}=1+u+v\)。在 \(D_{01}^e\) 的径向矩 \((h)_e(RZ)^e\) 之外，每个额外的平方模产生 R 及如下条件平均
\[
 H_i=hG_{ii}+eG_{iO}^2/Z,\qquad
 H_{ij}=h^2G_{ii}G_{jj}+hG_{ij}^2+
 \frac{e}{Z}\{hG_{ii}G_{jO}^2+hG_{jj}G_{iO}^2+2G_{ij}G_{iO}G_{jO}\}
 +e(e-1)G_{iO}^2G_{jO}^2/Z^2.
\]
这可以从对第 O 条边加一个独立 Schwinger 参数的秩一逆矩阵求出。

定义
\[
 E=(AB)^b(1+A+B)^{-3b},\qquad
 U_j^k=b A^b\int_0^B v^{b+j-1}(1+A+v)^{k-3b}dv,
\]
\(V_i^k\) 为交换 A、B 后的同式，并定义
\[
 W_{ij}^k=b^2\int_0^A\!\int_0^B u^{b+i-1}v^{b+j-1}(1+u+v)^{k-3b}\,dv\,du.
\]
用分部积分，所有整数移位都可降到 \(Y=(E,U_0^0,V_0^0,W_{00}^0)^T\)。例如
\[
 (b+i)W_{ij}^k+(k-3b)W_{i+1,j}^{k-1}=b A^i U_j^k ,
\quad
 (i+j+k-b)W_{ij}^k-(k-3b)W_{ij}^{k-1}=b(A^i U_j^k+B^j V_i^k).
\]
同理
\((j+k-2b)U_j^k-(k-3b)(1+A)U_j^{k-1}=b B^j(1+A+B)^k E\)。
初次从 \(k=0\) 解出 \(W_{00}^{-1}\) 时程序的符号写反，独立协方差计算出现 0.88 的缩放偏差。现已按上式修正并从原表重算，正确的关系是 \(3W_{00}^{-1}=U_0^0+V_0^0+W_{00}^0\)。

统一提出 \(8 e^{-3\gamma_E b}\Gamma(1-2b)/[b^2 h\Gamma(1+b)]\) 后，剩余被积函数是有理行向量乘
\[
 F=(qy)^{6b}(A+y)^{-2b}(B+q)^{-2b}Y .
\]
令 \(U=U_0^0,V=V_0^0,W=W_{00}^0\)。微分方程为
\[
 \begin{aligned}
 dE/b &= E\,d\log[AB/(1+A+B)^3],\\
 dU/b &= U\,d\log[A/(1+A)^2]+E\,d\log[B/(1+A)],\\
 dV/b &= V\,d\log[B/(1+B)^2]+E\,d\log[A/(1+B)],\\
 dW/b &= U\,d\log A+V\,d\log B.
 \end{aligned}
\]
[分部积分程序](../src/v20jetF_reduce.py) 依次取 A、B 的正半轴，再取 \(0<q<1\)。三套极点依次为
\[
 (0,-1,q-1,-1-B),\qquad(0,-1,-q,-q^2),\qquad(0,1,-1).
\]
每步用总导数 \(d[(x-x_i)^m F]\) 消掉非对数幂。定义推前后各分量为 \(b\int F\,dx/(x-x_i)\)。对其余变量求导时，不同极点给出 \(M_j(F_i-F_j)d\log(x_i-x_j)\) 项，\(M_j\) 为未乘 b 的矩阵留数。最终 [130 个非零有理系数](../results/v20jetF_dlog.json) 作用在 64 维函数的三套对数矩上。这里三次积分各乘了 b，因此统一系数中再除 \(b^3\)。

## 两端独立确定边界

[边界程序](../src/v20jetF_boundary.py) 分别处理 \(q=0,1\) 的尺度。\(q\to1\) 时，固定 A 的项为 \(y^{6b}\)，\(A=y t\) 给 \(y^{5b}\)。前者的 A 极点并为 \(0,-1,-1-B\)，B 极点并为 \(0,-1\)。在 \(B\to0\) 时的主项为 \(B^b\) 乘两函数
\[
 P=A^b(1+A)^{-3b},\qquad T=b\int_0^A u^{b-1}(1+u)^{-3b}du.
\]
基底顺序为 \((P,P,T,T)\)，外乘 \(A^{-2b}\)。软 A 情形的 t 积分分别给 \(b B(b,b)\) 和其一半，B 的列向量为 \((P,T,P,T)\) 乘 \((1+B)^{-2b}\)，此处 P、T 的变量换成 B。各正半轴用 \(x/(1+x)\) 化为 0、1 两字母的系统求解。上述分解可先引入独立的端点幂再延拓，重叠无尺度项为零。

从另一端 \(q\to0\)，除了固定 B 和 \(B=q t\)，对 \(B+q^2\) 的对数矩还必须取 \(B=q^2 t\)。这一项乘 \(q^{6b}\)，归一常数为
\(b\int_0^\infty t^b/(1+t)\,dt=-\Gamma(1+b)\Gamma(1-b)\)。
固定 B 的情形可交换 A 与 B，用部分分式将
\([(B+j)(1+A+B)]^{-1}\) 展开为 \([(B+j)^{-1}-(1+A+B)^{-1}]/(1+A-j)\)，其中 \(j=0,1\)。这样两端可以各自利用两字母系统算出，不用另一端的数值作输入。

[精确传输](../src/v20jetF_exact.py) 从 \(q=1\) 到 \(q=0\) 的正则化字母串取反序并乘 \((-1)^{|w|}\)。共用 [交错 Euler 和约化](../src/v20jetmix_exact.py) 的线性代数与周期表，权至六。两端留数矩阵在辅助解上存在半单零特征值。程序检查物理边界在对应投影上逐阶精确为零，因而仅在非零特征空间逆矩阵补端点项。另检查三组对数矩之和按矩阵留数组合为零。FFf 的两类质量组分别只剩 \(\pi^2,\zeta_3,\pi^4\) 和有理数。

## 复算和验证

沿用 Python 3.12，设置 PYTHONPATH 为 build/lib 与 src，单线程。输入为 v20jet4 生成的 [行表](../results/v20jet4_rows.jsonl.gz)。按顺序运行下列命令。

~~~powershell
python src/v20jetF_reduce.py
python src/v20jetF_exact.py
python src/v20jetF_orth.py
python src/v20jetF_cross.py
python src/v20jetF_path.py
python src/v20jetF_check.py
python tests/v20jetF_test.py
~~~

- [全路径对照](../results/v20jetF_path.json) 比较 64 维向量的两端独立传输，七个阶数共 448 项严格相同。另取四个有直接 Beta 答案的测试，积分权为 \(x_0x_1\prod_i x_i^{b+X_i} C_{01}^{-3b}(x_0+x_1)^t\)。用共享端点的三次推前和周期积分，28 个系数均与正交坐标下直接相乘的 Beta 函数严格一致。
- [数值对照](../results/v20jetF_check.json) 对正交 434 条使用直接 Gauss 函数、半区间递推与复圆，18 点、半径 .018，132 阶。对每个 \(I,J\) 的最大缩放差 \(4.06\times10^{-17}\) 以内。相交部分在两组分数、两个维数点的全部 30 种角核上，按原始六边 Gram 矩阵更新协方差，在 \(h+e\le0\) 时显式延拓最后一个 Beta 矩。120 项最大缩放差 \(1.12\times10^{-14}\)。两种误差都采用 \(|x-y|/(1+|x|)\)。这些数值检查不要求原始积分的各个单项在同一维数上绝对收敛。
- [快速测试](../tests/v20jetF_test.py) 核验行数、逐行颜色关系、角投影及各表求和。所有结果只对指定的两类质量分母有效，未计算其它内部分母，也未将其代入完整的端点重整化。

