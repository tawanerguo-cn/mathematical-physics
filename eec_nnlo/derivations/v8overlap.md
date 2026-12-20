# 五体未分辨交叠的局部减除与全维振幅证书

保持 Born、CDR、\(D=4-2\epsilon,\ a=\alpha_s/(2\pi)\)。以下均剥去 [cdr_phase](cdr_phase.md) 的整体相空间和自旋耦合因子。使用 [v8angular](v8angular.md) 中 120 标号求和除 12 的五体矩阵元，四体、三体相应除 4 和 2。颜色用 \(F=C_F,\ N=C_A,\ f=T_F n_f\)。为避免与传播子掩码混淆，旁观三腿在几何公式中编号 1、2、3。

## 1. 消掉 Gram 边与旁观对共线的交叠

取 \(h=h_{12}\)，此处 h 不表示 \(1-\epsilon\)。设
\(R=r_1+r_2,\ Q=q_1+q_2,\ x=r_1/R,\ y=q_1/Q,\ A=RQ/T,\ t=A-h,\ \xi=h/A\)。
这里 Q 仅表示比例。把 v7 的两条三角形约束分别对 Q 和 y 配方，
\[
 Q=R+T(1+h-2R)+2 b \sqrt{T(R-h)(1-R)(1-T)},\qquad
 y=x+(1-2x)\xi+2 g\sqrt{x(1-x)\xi(1-\xi)}.
\]
域为 \(0<h<R<1,0<x<1,\ |b|,|g|\le 1\)。由 \(R-h\ge0\) 和配方可验 \(0\le Q\le1,\ RQ\ge hT\)。两根合并按极限取值。此时
\[
 D_1=4ht x(1-x)(1-g^2),\qquad
 D_2=\frac{4(1-T)}{T}(R-h)(1-R)(1-b^2).
\]
\(dr_1dr_2dq_1dq_2dt=RQ\,dR\,dx\,dy\,dQ\,dh\) 为绝对测度。乘上 \(t^\epsilon(D_1D_2)^{-1/2-\epsilon}\) 得
\[
 T^2 \left[\frac{16(1-T)}T h x(1-x)(R-h)(1-R)\right]^{-\epsilon}
 \frac{dh\,dR\,dx\,db\,dg}{[(1-b^2)(1-g^2)]^{1/2+\epsilon}}.
\]
余下方位仍取归一化 Beta\((-\epsilon,-\epsilon)\)。角边 \(D_1=D_2=0\) 在这里只给独立的权重。原本固定 r、q 让 \(h_{12}\) 根撞上 Gram 端点，幂级数余量不一致，现可对 h 单独减除。[几何程序](../src/v8gram.py) 对两式作符号检验，再对五维 Jacobian 数值求导，含 \(h=10^{-12},b=-1+10^{-12}\) 的测试。

## 2. 真共线面的二阶极点消项

对任意两腿 \(i,j\)，令 \(s_{ij}=0,\ s_{ik}=x S_k,\ s_{jk}=(1-x)S_k\)，其它三条边任意。若一行分母有两次 \(s_{ij}\)，其它每个质量要么同时包含 i,j，要么都不包含。按树来源、颜色、\(\epsilon\) 幂分组，将双极点系数通分得 N。对全部十个无序对和全部四种来源，[有理多项式检查](../src/v8ideal.py) 证明
\[
 N|_{\rm col}=0,\quad
 [(\partial_{ik}-\partial_{jk})N]_{\rm col}=0\quad(k\ne i,j).
\]
用 \(S_k=s_{ik}+s_{jk}\) 和 \(d_k=s_{ik}-x S_k\) 作多项式坐标，即 \(N\in(s_{ij},\,d_k d_l)\)。在非退化的其它边上，角向偏移是 \(O(\sqrt{s_{ij}})\)，从而最坏只剩简单极点。相同证明适用于未平均的角方向。不能在未求和的 Feynman 图上删去二阶极点。[证书摘要](../results/v8ideal.json) 每项为双极点组数、须跨分母抵消的颜色与维数幂组数、乘回单项式数。完整的复核由代码从原始 CDR 迹重新执行。

## 3. 一条软腿同时共线

令 \(h=xu\)，考虑 \(x,u\to0\)，其余硬四体变量在非退化紧集。要求 \(T,S,v,R,Q|_{h=0}\) 远离 0、1，其余硬对不共线。允许 b、g 到端点，只要仍满足硬约束。由第 1 节和 v7 的 \(h_{13}\) 表达式，
\[
 y=x[1+O(\sqrt u)],\qquad h_{13}=x[1+O(\sqrt u)],\qquad
 d_k=O(x\sqrt u).
\]
这些量除去相应 x 幂后是 \(x,\sqrt u\) 的局部解析函数，界在上述角域一致。取小固定 \(u_0\)，第一腿到其它硬腿的不变量均与 x 同阶。含双重 12 的项由第 2 节至多为 \(O(1/(xu))\)。含单重 12 的项至多再有一个软边，其它项至多有两个软边，见传播子计数检查。故 \(x^2u\,\mathcal M_5\) 在此图上光滑延拓。

角权以外的奇异测度等于 \(x^{-1-2\epsilon}u^{-1-\epsilon}dx\,du\) 乘正则系数 \(\mathcal F(x,u)\)，包括 \(x^2u\mathcal M_5\) 与其它光滑因子。用
\[
 \mathcal F=[\mathcal F-\mathcal F(0,u)-\mathcal F(x,0)+\mathcal F(0,0)]
 +[\mathcal F(0,u)-\mathcal F(0,0)]+[\mathcal F(x,0)-\mathcal F(0,0)]+\mathcal F(0,0).
\]
第一项 \(O(x\sqrt u)\) 一致可积。第二、三项只分别留一次径向极点。末项在 \([0,X]\times[0,U]\) 的积分为 \(X^{-2\epsilon}U^{-\epsilon}\mathcal F(0,0)/(2\epsilon^2)\)。这里先取负实 \(\epsilon\)，再作亚纯延拓。未平均方位的 Beta 端点可先扣线性插值，其余光滑项被 \(1-y_{\rm az}^2\) 控制。

[共同角点算符](../src/v8corner.py) 从真实振幅保留唯一可能贡献的分母型，即一个 12 加一个 1k。分子把腿 1 置零，第二个软边除 x 后替为母腿与 k 的不变量。其余分母并腿。独立使用四体树的迹和标号，对每个颜色、每个 \(\epsilon\) 幂和任意六个硬不变量交叉相乘得到
\[
 \boxed{\lim_{x,u\to0} x s_{12}\,\mathcal M_5
   =\frac23\mathcal M_4[C_{\rm parent}]},\qquad s_{12}=Sxu .
\]
右侧每项按指定母腿乘 \(C_F\) 或 \(C_A\)。所以 \(x^2u\) 归一时再除 S。因子 2 是软极限，1/3 是本项目标号平均的比值。此角点 \(FNf,\kappa\) 为零。见 [逐色结果](../results/v8corner.json)。该图解决单软与其共线子区，以及其它尺度非退化时的 Gram 交叠。未覆盖两条独立软腿。

## 4. 两个独立共线对

对任意固定划分 \((i,j),(k,l),n\)，取三条非共线光线 \(K,L,n\)，\(A=2K\cdot n,B=2L\cdot n,H=2K\cdot L\)。令
\[
 p_i=xK+(1-x)\alpha n+u,\quad
 p_j=(1-x)K+x\alpha n-u,\quad
 u^2=-x(1-x)\alpha A,\quad u\cdot n=u\cdot K=0.
\]
另一对用 \(L,y,\beta,w\) 同理。此处 \(s_{ij}=\alpha A,\ s_{kl}=\beta B\)。总质量在展开中可变，取主系数后施加 \(A+B+H=1\)。记 \(X=x(1-x),Y=y(1-y), m=2-2\epsilon\)，\(d=2u\cdot L,g=2w\cdot K,j_*=2u\cdot w\)。独立平均两个 m 维横向单位矢量，保留的非零横向矩为
\[
 \frac{\langle d^2\rangle}{\alpha}=\frac{4XHB}{m},\quad
 \frac{\langle g^2\rangle}{\beta}=\frac{4YHA}{m},\quad
 \frac{\langle j_*^2\rangle}{\alpha\beta}=\frac{4XYAB}{m},\quad
 \frac{\langle dg j_*\rangle}{\alpha\beta}=\frac{8XYHAB}{m^2},\quad
 \langle d^2g^2\rangle=\langle d^2\rangle\langle g^2\rangle .
\]
例如取 n 为同一光锥轴并使 K 无横分量。L 的横向欧氏模方为 \(HB/A\)，两次应用单位球二阶矩即可给出第三个混合矩的正号。每个变量的幂次只需到 \(\alpha\beta\)，因为显式极点至多二阶。

第 2 节的多项式消项可以对各共线对分别做。固定硬分数和互相隔开的母方向，乘 \(s_{ij}^2 s_{kl}^2\) 后其它分母有一致正下界。解析展开在 \(\sqrt\alpha,\sqrt\beta\) 上分别从二次开始，故同时含 \(\alpha\beta\) 因子，不要求强排序。减掉两个单面再加回共同角点，余量相对 \(1/(s_{ij}s_{kl})\) 至少为 \(O(\sqrt{\alpha\beta})\)。用于角谱时这给出对光滑观测量的减除，或在非退化测量 Jacobian 图上的逐角减除。共同角点的测量取并腿后的值。两个探测器都在同一共线簇中的情形只贡献零角边界。

[完整计算](../src/v8double.py) 先对真实 120 置换组合 6697 行。剥去两对的显式分母后计算上述矩，并保留其它质量逆在 \(\alpha,\beta,\alpha\beta\) 上的导数，包括同一逆分母的二阶项。将 \(s_{ij}s_{kl}\langle\mathcal M_5\rangle\) 的共同极限直接化为有理式，然后独立构造下方候选式，在六变量多项式环交叉相乘。定义
\[
 T(H;A,B)=(1-\epsilon)
 \frac{2H(H+A+B)+(1-\epsilon)(A^2+B^2)-2\epsilon AB}{AB},
\quad q(X)=2/X-3-\epsilon,\quad
 g(X)=2(1-X)^2/X,\quad f_0(X)=2-4X/(1-\epsilon).
\]
所得非零颜色恰为
\[
\begin{aligned}
 F^3:&\quad T(H;A,B)q(X)q(Y)/6,\\
 F^2N:&\quad [T(B;H,A)g(X)q(Y)+T(A;H,B)q(X)g(Y)]/6,\\
 F^2 f:&\quad [T(B;H,A)f_0(X)q(Y)+T(A;H,B)q(X)f_0(Y)]/6.
\end{aligned}
\]
其它三列 \(FN^2,FNf,\kappa\) 严格为零。这里 1/6 是裸核归一约定。一个固定的两对划分不能把这个系数当成全相空间总重数。[输出](../results/v8double.json) 存放独立生成的分子分母。

在使用归一化 \(\mathrm{Beta}(1-\epsilon,1-\epsilon)\) 分数平均的局部模型中，三种因子可直接换成
\[
 \bar q=-4/\epsilon+5-\epsilon,\quad
 \bar g=-4/\epsilon+4+(1-\epsilon)/(3-2\epsilon),\quad
 \bar f_0=2-2/(3-2\epsilon).
\]
这是由 \(\langle1/X\rangle=4-2/\epsilon,\ \langle X\rangle=(1-\epsilon)/(2(3-2\epsilon))\) 得出。两个质量各积至独立上界 \(\eta_1,\eta_2\) 的幂因子为 \((\eta_1\eta_2)^{-\epsilon}/\epsilon^2\)。[核验](../src/v8gram.py) 在 \(\epsilon=-0.47\) 积原始分数函数。把局部模型解析延至全部分数允许算反项，但分数端点还与双软、软三共线相交，须减重。上述公式没有把这些延拓反项直接叠加到天线主表。

## 5. 将独立双共线反项解析投到任意角

给出一套明确的延拓选择。两个喷注质量独立积到 \(\eta_1,\eta_2\)，以三体零质量方向定义测量，采用主阶因子化测度。它的积分和相应局部减项须配对。若更换延拓，其差由其它减项和有限重映射补偿。

在事件测量求和前先把五体振幅作 \(5!\) 平均，此时第 4 节结果要再除 10。无序两对加一个单腿有 15 种划分。对每个三体树，劈裂后的同向能量相加，测量还原三体 EEC。三项 T 经过重标记后给同一带角测量的三体积分。总因子 \(15/(10\cdot 6)=1/4\)。以 \(\mathcal A_D(z)\) 表示剥去 \(C_F\) 的全维 LO，\(c_\epsilon=e^{\gamma_E\epsilon}\Gamma(1-\epsilon)/\Gamma(2-2\epsilon)\)。每个劈裂的 \(ds\,d\Phi_2(s)/(2\pi)\) 与 \(d\Pi_n\) 的比给 \(s^{-\epsilon}ds\) 及归一化方向，再乘 \(\mathcal N_5/\mathcal N_3=c_\epsilon^2\)。于是
\[
 \boxed{\mathcal D(z,\epsilon)=
 \frac{c_\epsilon^2(\eta_1\eta_2)^{-\epsilon}\mathcal A_D(z)}{4\epsilon^2}
 (F^3\bar q^2+2F^2N\bar q\bar g+2F^2 f\bar q\bar f_0)} .
\]
为明确 \(\mathcal A_D\) 的全部高阶项，记 \(h=1-\epsilon\) 及
\[
 L(i,j,k)=z^i(1-z)^j\,\mathrm B(a,b)\,
 {}_2F_1(2h+1+i+j,a;a+b;z),
 \quad a=2h+i+j+1,\quad b=2h+i+k+1 .
\]
对有序三元组求三个循环移位的和，以 \(\Sigma L(i,j,k)\) 表示。则
\[
 \mathcal A_D=\frac{c_\epsilon[z(1-z)]^{-\epsilon}}{2\mathrm B(h,h)}
 \left[2\Sigma L(1,-1,-1)+h\Sigma\{L(0,1,-1)+L(0,-1,1)\}
 -2\epsilon\Sigma L(0,0,0)\right].
\]
直接把 \((zt(1-t)/(1-zt),t(1-z)/(1-zt),1-t)\) 三条边代入 T，测量后权为 \([t(1-t)/(1-zt)]^{2h}/(1-zt)\)。固定 Born 自旋的 h 与 \(\mathcal N_3\) 中的 \(1/h\) 消掉。有限项可由 \(\partial_\epsilon^4(\epsilon^4\mathcal D)|_0/24\) 逐点直接求得。

[计算](../src/v8dcangle.py) 取单位上界，在九个 z 分别与 \(\epsilon=-0.17,0\) 的直接积分核对，零阶还和原 LO 解析式比较。两套复圆周从四阶极点至有限项的数值见 [表](../results/v8dcangle.json)。单独这套延拓的 \(F^3,F^2N\) 四阶极点为 \(4\mathcal A_4,8\mathcal A_4\)，\(F^2f\) 三阶极点为 \(-8\mathcal A_4/3\)。它们不应与物理 RR 的极点直接比较。相同的软流可向多个母方向分配，整域延拓会重复计数。尚需对双软和三共线交面实施相同映射下的包含排除。
