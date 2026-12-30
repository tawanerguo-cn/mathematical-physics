# D 五体真实 34 共线面的消项和转折层的联合去切

在 [v7ds](v7ds.md) 的两个硬角点内，取真实软对总方向与两条硬夸克线隔开的光滑窗。在这个窗内可以去掉对次级对质量与能量平方比的下界。需要同时平均真实劈裂方位和胶子方位。只对劈裂角作四点平均，在移动的反项极点附近仍可留下不可用于支配收敛的绝对值界。

约定同 [v5d5](v5d5.md)。以下是减除后四维 D 层的切截渐近，沿用修订的 \(E_G\)、标号平均、平方根自旋开关和 \(f=z(1-z)\phi\)，\(\phi\) 光滑。\(D\) 剥去 \((N_c-1/N_c)N_c n_f\)。这里没有对 CDR 裸贡献提前取四维极限，也没有将本层的技术切改动加到主表上。

## 1. 真实 34 留数的独立证书

这一节不限制软硬能标。记 \(s=s_{34}\)，取 \(K^2=0\)，\(p_3+p_4=K+s p_5/H\)，
\[
 H=2K\cdot p_5,\quad A=2K\cdot p_1,\quad B=2K\cdot p_2,\quad
 a=s_{12},\ b=s_{15},\ c=s_{25},\quad
 x=s_{35}/H,\quad y=1-x,\quad P_x=x^2+y^2.
\]
方位是在垂直于 \(K,p_5\) 的二维平面上取。令 \(A_1=A,A_2=B,b_1=b,b_2=c\)。则
\[
 s_{i3}=xA_i+\sqrt{s} L_i+y s b_i/H,\quad
 s_{i4}=yA_i-\sqrt{s} L_i+x s b_i/H,\quad
 \langle L_iL_j\rangle=xy(A_i b_j+A_j b_i-Hs_{ij})/H .
\]
最后一式来自二维单位圆二阶矩。

[精确程序](../src/v8ds.py) 从 303 块 CDR 迹取四维实核，用 \((l+1)4^p/1024\) 加权。分别对显式 \(s^{-1},s^{-2}\) 的分母组通分。二阶极点组分子 \(N\) 在共线上及沿两条 \(D_i=\partial_{i3}-\partial_{i4}\) 的一次导数均严格为零。因而只对分子作用
\[
 \partial_s+\sum_i (b_i/H)(y\partial_{i3}+x\partial_{i4})
 +\tfrac12\sum_{ij}\langle L_i L_j\rangle D_iD_j ,
\]
分母保留不含显式 \(s^{-2}\) 的共线值。对固定哈希的源天线用同一运算。以下等式均为平均后的 \(1/s\) 系数，余下运动学取共线值，公共测量暂略。
\[
 \begin{aligned}
 R_D &\longmapsto \frac{P_x}{8}
  [A40(a,b,A,c,B,H)+A40(a,A,b,B,c,H)],\\
 E_G(1)&\longmapsto P_x\,sd30(b,A,H),\\
 E_A(1)&\longmapsto P_x\,sd30(A,b,H).
 \end{aligned}
 \tag{1}
\]
其中 \(sd30\) 指源函数 sd30y5map，\(E_G=B40i+E30\,Q30(A,b,H)\) 写的是映射到共线面后的参数。\(G30\mapsto P_x\)。换 \(1,2\) 也成立。[记录](../results/v8ds.json) 中一次、二次组各 30、27 个非零分母组，通分分子各 32723、80550 项。实核留数约分后分子 1470 项，三个交叉乘积残差全为零。

测量亦能逐项相消。DAK(5,4,3) 给 \(5,K\)。共线面上 DAK2(5,3,4,1) 退为 DAK(5,K,1)，DAK2(1,5,4,3) 退为 DAK(1,5,K)。程序检查了两个平方根的平方及各映射的三个独立矢量系数，取物理正根。真实测量连续并腿。故第一行抵消 \(G30\,A40\)，后两行分别抵消两个 \(G30\,sd30\,TW_3\) 迭代。这里先从 5 开始合并次级对。先消去 5 的另一组 \(A30(B40W_4-E30\,TW_3)\) 有自己的移动极点，须另外处理。式 (1) 不假设这后一组在联合极限正则。

## 2. 结论与分区

沿用 [v7ds 第 1 节](v7ds.md) 的 \(P=p_1,J=p_2,2P\cdot J=1\) 坐标。对 \(q_i=p_i/\lambda\) 固定 \(X=2P\cdot(q_3+q_4)=1\)，记
\[
 \begin{aligned}
 &\alpha_3=x,\quad \alpha_4=y=1-x,\quad
 \mathbf k_3=x\mathbf R+\sqrt{xyu}\,\mathbf e,\qquad
 \mathbf k_4=y\mathbf R-\sqrt{xyu}\,\mathbf e,\\
 &\beta_i=|\mathbf k_i|^2/\alpha_i,\quad
 Y=|\mathbf R|^2+u,\quad u=2q_3\cdot q_4,\quad
 t=b/\lambda,\quad \rho=\lambda/c,\quad \tau=b/c=t\rho,\quad
 R_g=\sqrt{bc}/\lambda=\sqrt{t/\rho}.
 \end{aligned}
\]
\(\mathbf n\) 为胶子方位，\(\mathbf e\) 为相对方位。此处 \(x\) 换成用 \(P\) 定义的分数。共线面上分数相同，两种相对横平面的自然等距对应由模去 \(K\) 方向得到。式 (1) 可照用，因二阶极点分子已无零次、一次项。角测度是 \(dx\,du\,d^2\mathbf R/\pi\,d\varphi_e/(2\pi)\)。取光滑窗 \(\chi(Y)\)，支撑于 \(0<Y_-\le Y\le Y_+<\infty\)，故小 \(u\) 时 \(|\mathbf R|\asymp1\)。等价地可在两个硬线间的比值 \(s_{2,(34)}/s_{1,(34)}\) 上取窗。对另一角点用相应反射的窗。

取 \(c,\rho,\tau\) 充分小，\(s_{34}\) 是最小边。归一化后的这条边记 \(m=\lambda^2u/S\)，\(S\) 是归一化前所有边之和。记 \(D_\chi(\eta)\) 为两角点在 \(m<\eta\) 所丢弃的积分。则
\[
 \lim_{\eta\downarrow0}\frac{D_\chi(\eta)}
 {\sqrt\eta\log^2(1/\eta)}
  =\frac5{48}{\cal I}_{f,\chi},\qquad
 {\cal I}_{f,\chi}=\int\frac{dx\,du\,d^2\mathbf R}{\pi\sqrt u}\,
 \chi(Y)\langle V-H\rangle_{\varphi_e}.
 \tag{2}
\]
\(V,H\) 为 v7ds 第 1 节已带测量的量。窗不约束衰变内角及劈裂分数。固定正 \(u\) 下系数、面积和内部自旋抵消均按 v7ds，因 \(\chi\) 只依赖总动量。所需新增估计是小 \(u\) 带在 \(\eta\to0\) 后按上式的单位至多 \(O_\chi(u_0^{1/6}(1+|\log u_0|)^3)\)，下文给出。此界同样可用于 \(4u/(1+Y)^2<u_0\)，即软对在 \(P+J\) 静系中的质量能量比切截。**常数依赖 \(Y_\pm\)**，不能由此同步解除总方向窗。取序令窗趋 1 后才由 [v6ds 式 (3)](v6ds.md) 得到 \(M_0\) 的 \(-25\pi^3/384\)。

### 2.1 两个小分数区

以下控制 \(bc\lambda^3{\cal K}\)，壳指对 \(b,c\) 各一次倍频及硬相对方位积分。记 \(\xi=\min(x,y)\)，取足够大常数 \(K_0\)。

* 在 \(\xi>K_0u\) 上定义 \(L=\sqrt{u/(xy)}\)。令 \(\mathbf e\) 取四个九十度相差的方向。各腿 \(\beta_i,\widetilde\alpha_i=s_{i5}/(\lambda c),\alpha_i\) 两两可比，因为斜率在 \(\mathbf R\) 的 \(O(L)\) 邻域中。最小边条件只留下 \(b\ge\lambda^2u\)。去掉显式 \(u^{-1}\) 后，真实项和先合并次级对的项可按 \(L\) 展开，零次由式 (1) 抵消，一次为奇函数。余项还原后为 \(O(1/\xi)\)，细节见第 3 节。
* 在 \(\xi\le K_0u\) 上，较小腿写作 \(q_i=u\widehat q_i\)，有 \(2\widehat q_i\cdot q_j=1\)。两条 \(\widehat q_i,q_j\) 能量在紧正区，相对方向分离。引入 \(\epsilon=\xi/u\)，测度多出 \(u\,d\epsilon\)。本区只需 \(O(1/u)\) 的壳与 \(d\epsilon\) 平均界。不能直接把 v7ds 的 \(u_0\) 依赖常数当作此界。所需的额外一次软权见第 4 节。

## 3. 真实共线区的正则余项

先不含先消去 5 的组。在 \(t\le\delta\) 和 \(\Delta=1/t\le1/\delta\) 分别用 v7ds 第 2、7 和 8 节的齐次权。\(\delta\) 固定且小。有序侧的基底以胶子为轴，改变 \(\lambda\) 和分数的因子在本区光滑且可逆。做方位消项时固定同一个原始基底。

### 3.1 振幅分母

以较小腿为 3 为例。对十边再加独立权
\[
 (0,1,0,0,1,0,0,1,1,0).
 \tag{3}
\]
这相当于把 \(q_3\) 整体乘小量，在本节即 \(\xi\)，并保留 \(u/\xi\) 的显式极点。[程序](../src/v8ds.py) 验证 RR 各质量和分母存在同时达到旧权和新权的单项式。RR、约分后 \(E40i,B40i\) 的新最低次数都是 \(-1\)，交换 3、4 也成立。特别是 \(E40i\) 在未化简的源表达式上直接数幂会给错一阶。提取这些幂后，和分母在正紧区，\(s_{i5}/(\alpha_i c\lambda)\) 有下界。只剩显式 \(L^{-4}\) 或 \(L^{-2}\)。二重极点分子零次和一次消失，故乘 \(u\) 后对 \(L\) 有一致二阶导数界。具体地可先对原解析分子取四阶 Taylor，再除掉 \(L^2\)。有序区 \(1/\Delta\) 由 RR、\(E_G\) 的共同双软硬测量相消。非有序区 \(t/\rho\) 乘的行列式至多 \(O(\xi\sqrt\tau L)\)，其平方已提供 \(\tau L^2\)。这两处消项均是解析恒等式，除去相应零因子后再作方位展开。

### 3.2 三体映射

列出在小 \(L\) 展开时易失去一致性的项。以下 \(O\) 界对从解析式中提出的因子也适用于至多两阶 \(L\) 导数。

1. \(E_A(1)\) 的 DAK2 取输入 \((b,\lambda y,\lambda c\widetilde\alpha_3,\lambda^2u,\lambda c\widetilde\alpha_4,\lambda x)\)。\(r_1\) 只依赖总动量，\(r_2=O(\lambda u/y)\)。在 \(t\) 小时，根号内除 1 外各项为 \(O(t+c)\)，因为凡除以 \(x\) 的 \(s_{35},s_{34}\) 分别带 \(x,u\)，且 \(u\le xyL^2\)。末系数可为 \(O((t+c)/x)\)，但它总乘 \(q_3=O(x)\)。末输出除以 \(\lambda\) 后，正光锥分量有下界，横动量为 \((1-r_1)R_g\mathbf n+O(1)\)。所以即使横向位移趋无穷，\(\lambda TW_3\) 及导数仍有界，由 [v6ds 的三体公式](v6ds.md) 中的胶子能量分母可见。有序侧用 v7ds 第 8.3 节的 \(cTW_3\) 界，分母含小腿时可先提取该腿的分数，余下比值有界。\(E_A(2)\) 簇质量至少为 \(c\)。
2. \(E_G(1)\) 最敏感的是 DAK2 的硬分母 \(b\)。记输入 \((A,B,C,D,h,b)\)，令 \(U=A+B\asymp\lambda c,\ V=C+D=\lambda,\ h=\lambda^2u,\ S'=U+V+b+h\)。有 \(A/U-C/V=O(xy\sqrt\tau L)\)。当 \(t\) 小时 \(1-r_i\asymp c\)。根号平方的主部为
\[
 1+4r(1-r)UV/(bS'),\qquad r=V/(U+V).
\]
相对误差 \(O(\rho L^2)\)。为看清此界，设 \(r_1=(C+h)/(A+C+h),r_2=D/(B+D+h)\)，则 \(r_i-r=O(c\sqrt\tau L+\lambda L^2)\)，而 \((Cr_1+Dr_2)/V-r=O(c\tau L^2+\lambda u)\)。线性偏差由加权和消失。根号平方中的行列式 \((bh-AD-BC)^2-4ABCD\) 绝对值至多常数乘 \(bhUV\)，直接代入两式即得界。首硬系数的分子为 \((1+\rho_{\rm map})S'-2(Cr_1+Dr_2)-h(r_1+r_2)+(AD-BC)(r_1-r_2)/b\)。末项除以 \(\lambda\) 至多 \(O(c^2\rho L^2+c\lambda\sqrt{\rho/t}\,L^3)\)。此处用 \(t\ge\lambda xyL^2\)，后一项实际还带 \(xy\)。故首系数相对其共线值的变化为 \(O(L^2)\)，这一说法也直接由 \((\rho_{\rm map}-1)/(t+c)\) 在首系数中的正项得到。导数界在从 0 到实际 \(L\) 的整个线段成立。胶子输出除以 \(\lambda\) 后的横坐标为首系数乘 \(R_g\mathbf n\) 加有界量，正光锥分量有下界且有界。仍可用上一项的能量论证。\(E_G(2)\) 的硬分母为 \(c\)，有序侧两项按 v7ds 第 8.3 节有相同的软差分界。

### 3.3 两级映射和移动硬共线

DAK(5,4,3) 的 \(x_{\rm map}-1,y_{\rm map},z_{\rm map}\) 依次为 \(O(\rho u),O(\rho u/y),O(\rho u/x)\)。乘相应动量后
\[
 \mathbf v=\mathbf g_\perp/\lambda=(1+O(\rho u))R_g\mathbf n+O(\rho u),
 \qquad \mathbf w=\mathbf s_\perp/\lambda=\mathbf R+R_g\mathbf n-\mathbf v .
\]
在 \(t\) 小时 \(\rho R_g=\sqrt\tau\)，所以 \(|\mathbf w|\asymp1\)。共线时 \(\mathbf v=R_g\mathbf n\)。\(E30\,Q30\) 的首次映射正是这个映射的倒序。它只使用 \(s_{1g},s_{1s},s_{gs}\) 等三边的多项式及 \(s_{gs}\) 和簇质量分母，均可直接按 v7ds 的权取界。

对 \(R_g\) 小的情况，先按 v7ds 式 (3) 合并含 \(s_{1g}\) 极点的 \(A40,C,D\)。在此组提出 \(u G30\) 的尺度因子后，随 \(\mathbf v\) 的因子可写成
\[
 R_g^2\,N(\mathbf v)/|\mathbf v|^2,\qquad
 |N(\mathbf v)|\lesssim|\mathbf v|,\quad |\nabla N|\lesssim1 .
\]
后一式由该处的独立 \(y_{\rm map}\) 论证，\(\partial_y N=O(|\mathbf v|)\)，实际 \(|\partial_{\mathbf v}y_{\rm map}|\lesssim1/|\mathbf v|\)。固定其它坐标后比较 \(\mathbf v\) 与 \(R_g\mathbf n\)。在 \(R_g\gg\rho u\) 用一次差分，误差 \(O(\rho u)\)。在 \(R_g\lesssim\rho u\) 时用 \(db/b\,d\varphi_n\) 及 \(\mathbf v\) 平面上的一次反幂积分，壳均值 \(O(R_g)\)。Jacobian 一致，因为固定 \(c,\lambda\) 时对 \(R_g\mathbf n\) 的导数为单位阵加 \(O(\rho u)\)。其余实际坐标改变量为 \(O(u)\)。故在 \(u^{-1}\) 还原前，以共线映射替代首次映射造成的壳误差为 \(O(u)\)。这一步只用于首个 DAK 的输出，不能把 \(G30\) 的分数依赖同时冻结。\(uG30\) 除去 \(\lambda^{-2}\) 后仍按 \(L\) 展开。大 \(R_g\) 时 \(\mathbf v\) 相对变化为 \(O(\rho u)\)，末次 D 映射的横坐标仍为受相对控制的位移加有界量，适用第 3.2 节能量界。另一序无 \(s_{1g}\) 极点。对有序侧 \(\Delta\) 小时 \(R_g\) 已大，使用 v7ds 第 8.4 节先固定实际映射角的 \(\Delta\) 差分，此处还满足 \(|\mathbf w|\asymp1\)，参数导数无附加小角分母。

由此真实项与先合并次级对的项在还原 \(u^{-1}\) 前，除 \(O(u)\) 的壳误差，均有有界的二阶 \(L\) 导数。其中四方位平均对 \(L\to-L\) 为偶，零次由式 (1) 消失。于是 \(L^2/u=1/(xy)\) 即为所需的界。

## 4. 一条次级腿比另一条软 \(O(u)\)

在第 2.1 节第二块区域，非有序侧令 \(\epsilon=\alpha_i/u\)，有序侧沿胶子改用 \(\epsilon=v_i/u\)，\(v_i\) 见 v7ds 第 8 节。两侧大腿各投影正且有界，小腿的 \(\alpha_i/u,\beta_i/u,\widetilde\alpha_i/u\) 上界均为常数。归一化前 \(s_{34}\) 最小给 \(\epsilon\gtrsim\rho\)，以及 \(\beta_i/u\gtrsim\lambda\) 和对初级线的相应下界。非有序侧用了 \(\sqrt\tau\ll\sqrt\rho\)，当 \(t\) 不小时切换到有序侧。此处 \(\widehat q_i\) 可在紧正能量范围内碰到单一硬方向。

1. 真实树、\(E40i,B40i\) 用权 (3)，故去掉 \(1/u\) 后各单项式满足 v7ds 第 7.1、8.2 节的 \(\epsilon,\rho,t\) 或 \(\epsilon,\Delta,\tau\) 界。程序检查了新增权与小分数权的同时最低幂。非有序侧行列式为 \(O(u\sqrt{\epsilon t\rho})\)，不会减弱此界。有序侧 \(\Delta/\epsilon\) 的同阶留数消失是 v7ds 第 8.2 节对任意软动量的恒等式，把小腿和 \(s_{34}\) 同除 \(u\) 再代入即可。余项在除去 \(1/u\) 后至多 \(O(1/\sqrt\epsilon)\)。有序区的 \(E_A\) 硬胶子能量下界仍成立，例如 DAK2 的 \(F=s_{13}\) 多带 \(u\) 时，\(s_{35},s_{34}\) 也多带 \(u\)，末系数乘的矢量是 \(u\widehat q_3\)。\(E_G\) 只对含小腿的分数同时约去 \(u\)。非有序区三体测量直接用簇质量下界。
2. 先合并次级对时，\(\mathbf v-R_g\mathbf n=O(\rho u R_g+\rho u/\sqrt\epsilon)\)，故第 3.3 节的实际角积分有界。\(G30\) 多带 \(1/u\)。大腿与两硬方向分开，\(\mathbf w\) 不退化。
3. 先消去 5 的有序区，若 \(\sigma=s_{3K}\asymp\lambda c v_3\)，v7ds 第 8.4 节的 \(\rho/(v_3v_4)\) 界为 \(O(1/u)\)。\(K\) 为 DAK(1,5,4) 或 DAK(2,5,4) 的第二输出。若发生接缝处的小 \(\sigma\)，只可能是未映射的腿 3 较软且 \(v_3\asymp u\rho\)。用 \(\widehat q_3\) 作该节的相对斜率 \(\mathbf l\)，现在 \(j=\sigma/\lambda^2\asymp u|\mathbf l|^2\)，\(s_{I3}\gtrsim\lambda u\rho\) 在小 \(|\mathbf l|\) 区仍保证第二次 DAK 的 \(\theta/x_{\rm map}=O(c|\mathbf l|^2)\)。v7ds 式 (5) 留下可积的 \(1/(\sqrt u |\mathbf l|)\)。若映射的腿 4 较软，\(K\) 相对胶子方向的偏移不增大，可在该节 \(2p_5\cdot K\) 公式中直接用 \(V=O(\lambda c u)\)。从 2 消去 5 同理。
4. 非有序侧从 2 消去 5 时，v7ds 第 7.3 节的 \(t\rho/(\alpha_3\alpha_4)\) 界为 \(O(1/u)\)，因为较软腿对 \(P\) 的斜率界用 \(\alpha_i/\beta_i\gtrsim\rho\)。从 1 消去 5 时，若映射的腿 4 较软且 \(t\gg\alpha_4\)，则 \(j\asymp1/\rho\)，\(bc\,A30\lesssim 1+t/\alpha_4\)，乘 \(1/j\) 仍为 \(O(1/u)\)。其余情形 \(bc\,A30\lesssim1\)，只须看 \(j\ll u\)。写 \(a=\alpha_4,p=\alpha_3\)，\(Z\) 为首映射的末系数，\(A=2P\cdot K/\lambda\)。精确有
\[
 A=(1-Z)a+\frac{t^2}{t+c\widetilde\alpha_4},\quad
 \mathbf g=\frac{(1-Z)a}A\left(\frac{\mathbf k_4}a-\frac{\mathbf k_3}p\right)
 +\frac{d_4}A\left(\mathbf n-\sqrt\tau\frac{\mathbf k_3}p\right),\quad
 j=pA|\mathbf g|^2,\quad d_4=\frac{R_gt}{t+c\widetilde\alpha_4}.
 \tag{4}
\]
小 \(j/u\) 要求 \(d_4\asymp\sqrt{ua/p}\)。若腿 4 较软则此为 \(u\sqrt\epsilon\)，腿 3 较软则为 \(1/\sqrt\epsilon\)。由 \(d_4\le R_g\)、\(w'\asymp ct/a\) 得 \(\sqrt{w'}\gtrsim\sqrt{\lambda u/p}\)，开关打开。以 \(\mathbf l=\sqrt{pA/u}\,\mathbf g\) 代换 \((\log b,\varphi_n)\)，危险带上 Jacobian 有正上下界。的确，映射小腿时 \(t/a\) 在危险带必须小，否则 \(d_4/(u\sqrt\epsilon)\) 至少为常数乘 \(1/\sqrt{u\rho}\)。保留小腿时 \(t/a\) 已小。式 (4) 归一后为单位向量加径向项，径向对数斜率在 \([1/2,3/2]\) 内，误差及导数为 \(O(\sqrt\delta+c+t/a)\)，因 \(\tau/\epsilon\lesssim\delta\)。用 v7ds 式 (5)，留下至多 \(1/(u\sqrt{\beta_3/u}|\mathbf l|)\) 的界。式 (5) 中第二次映射用到 \(\lambda j/\alpha_3\lesssim c|\mathbf l|^2\)，大腿保证 \(B\asymp\lambda\)。若腿 3 较软，\(1/\sqrt{\beta_3/u}\) 在 \(\widehat q_3\) 的二维方向上局部可积。这里在固定 \(u,\mathbf R\) 时，\(\beta_3/u=|\sqrt\epsilon\mathbf R+\sqrt{1-u\epsilon}\mathbf e|^2\)，零点附近的面积因子非退化。

这些界均乘 \(u\,d\epsilon\)，故本区无附加的对数面积。

## 5. 映射共线极点逼近真实极点

回到 \(\xi>K_0u\)。先消去 5 时，有序侧的 \(j\) 与 \(v_3/\rho\) 可比，因为此处两条软腿的方向都离开胶子。用 v7ds 第 8.4 节第一种界，得 \(O(1/\xi)\)。非有序侧从 2 消去 5 同理。只看从 1 消去 5 的式 (4)。定义
\[
 D=\frac{R_gt}{a(t+ca)},\qquad h=L+D .
\]
若 \(t/a\gg1\)，有 \(p\asymp1\)，\(j\asymp 1/\rho\)，用第 4 节的粗界。若 \(t/a\) 有界而 \(D\) 有固定正下界，在 \(L\) 足够小时 \(j\gtrsim paD^2\)。所以这两区也都只要 \(O(1/\xi)\)。以下 \(h\) 小，\(bc\,A30\) 有界。

### 5.1 奇项与反演

由 \(D^2=(t/a)^3/[\rho a(t/a+c)^2]\) 得 \(t/a=O(D^{2/3})\)，\(\sqrt\tau=O(D^{1/3})\)。故
\[
 \mathbf g=\mathbf g_0+O(h^{4/3}),\qquad
 \mathbf g_0=-L\mathbf e+D\mathbf n,\qquad
 j\asymp pa|\mathbf g|^2.
 \tag{5}
\]
式中取腿 3 为 \(+\mathbf e\)。误差对 \(\log b,\varphi_n\) 的一次导数同阶，因 \(Z=O(t/a)\)，\(\widetilde\alpha_4/a=1+O(\sqrt\tau)\)。开关在整个邻域打开。事实上 \(w'\asymp ct/a\)，
\[
 \frac{\lambda u}{\sqrt{ct/a}}\lesssim\sqrt{\rho a u},\qquad
 \frac{\lambda paD^2}{\sqrt{ct/a}}=p\sqrt{ct/a}\,(t/(t+ca))^2 .
\]
第一式用了最小边条件。这也适用于 v5 的带平方根下限窄开关，只需进一步缩小邻域。

以 \(I,K\) 为 DAK(1,5,4) 输出，\(B=s_{I3}+s_{IK}, C'=s_{J3}+s_{JK}\)，在这里 \(B,C'\asymp\lambda\)。定义带原系数的有符号差
\[
 T=bc\,A30\,\lambda^3[(B40W_4)_{\rm switch}-E30(TW_3)_{\rm it}].
\]
固定其余参数，把斜率差 \(\mathbf g\) 作局部二维坐标，则
\[
 T=\frac{1}{pa}\left(\frac{F(\widehat{\mathbf g})}{|\mathbf g|}+O(1)\right),
 \qquad F(-\mathbf v)=-F(\mathbf v).
 \tag{6}
\]
这里 \(F\) 与 v7ds 的测量符号无关。说明导数的一致性如下。

* 保持 \(I,J\) 和 \(p,A,\mathbf k_3/p\) 固定，让 \(K\) 按斜率变动。每个输入除以自己的能量尺度后光滑，\(A/a\asymp1\)。总质量归一化和去静系的变换也是光滑的。绕软对的空间轴旋转时，软对的轴长除以 \(\lambda\) 有下界。旋转后两条腿的长度仍为各自原长度，转动表达式对小分数同样可微，因为任一条腿都可单独绕该轴转动。
* 用 \(x'=s_{I3}/B,y'=s_{J3}/C'\)，有 \(x',y'\asymp p,\ 1-x',1-y'\asymp a\)，\(x'-y'=O(pa|\mathbf g|)\)。这适用于两种旋转。把 \(B40\) 的 \(\sigma^{-2}\) 项通分，\(\sigma=\lambda^2 j\)。在 \(\sigma=0\) 时其分子正比 \((x'-y')^2\)，剩余显式 \(\sigma\) 只除以 \(B,C'\) 和相应的正质量和。乘 \(j\lambda^3 W_4\) 后，可能的角因子是光滑函数乘 \((x'-y')^2/(pa|\mathbf g|^2)\)。直接沿 \(\mathbf g=r\mathbf v\) 作有符号 Taylor，即知至二阶径向导数及方位导数有界。第二次 DAK 的 \(\sigma/B=O(\lambda pa r^2)\)，再除以任一分数也有界。\(\lambda TW_3\) 与 \(\sigma E30\) 有同样性质。
* \(jT\) 的零次项由 v7ds 第 3 节的自旋留数精确消去。一阶项对 \(\mathbf v\mapsto-\mathbf v\) 为奇，余项 \(O(r^2)\)。这给式 (6)。在 \((\mathbf n,\mathbf e)\) 同变号时，除显式 \(\mathbf g\) 外，\(F\) 的其余参数改变至多 \(O(h^{1/3})\)。例如 \(I=P+p_5+p_4-K\)，其中 \(p_5\) 的横分量变化为 \(O(c\sqrt\tau)\)，\(p_4,K\) 在各自尺度上改变 \(O(h)\)。\(bc\,A30\) 对 \(\widetilde\alpha_4/a\) 有界光滑。上述分数均按自身尺度计相对变化。

### 5.2 在移动极点附近先作壳积分

在 \(b\) 的倍频壳内记 \(h\) 为相应量级，\(D\) 的对数斜率介于 \(1/2,3/2\)。若 \(D\) 与 \(L\) 不可比，\(|\mathbf g_0|\gtrsim h\)。把式 (6) 在同时变号的两点平均，首个奇项抵消。由式 (5) 得余项 \(O(1/(pa h^{2/3}))\)。

若二者可比，用 \(\mathbf g_0/h\) 作 \(d\log b\,d\varphi_n\) 局部坐标，坐标分母取壳常数。真实角坐标与之相差 \(C^1\) 意义下的 \(O(h^{1/3})\)。在半径为 \(O(h^{1/3})\) 的盘内，对每个像各用 \(1/|\mathbf g|\) 绝对积分，贡献 \(O(1/(pa h^{2/3}))\)。盘外用一次差分，多一个 \(1+|\log h|\)。故整壳的配对积分满足
\[
 |\langle T\rangle_{\rm shell}|\lesssim
 \frac{1+|\log L|}{xy L^{2/3}} .
 \tag{7}
\]
由于 \(b\ge\lambda^2u\) 与角无关，截短的壳也可这样估计。此证明保留了两个像各自的真实极点位置，在分母内把两者强行替成同一近似在奇点处并不成立。

### 5.3 边界与去限

在固定 \(b,c,u,\lambda,x,\mathbf R\) 下，归一化前总质量 \(S\) 不含 \(\mathbf e\)，对 \(\mathbf n\) 的依赖来自 \(-2\lambda c\sqrt\tau\,\mathbf n\cdot\mathbf R\)。整体相空间的光滑因子可并入式 (6)。对于锐切 \(m<\eta\)，可先令 \(S_0\) 为去掉此项的值并用 \(\lambda^2u<\eta S_0\) 作配对。两者之差要求 \(\lambda\asymp\sqrt{\eta/u}\)，且 \(\lambda\) 的相对宽度为 \(O(\lambda c\sqrt\tau)\)，因为 \(\partial_{\log\lambda}\log(\lambda^2/S_0)\) 在固定 \(b,c\) 时有正下界。为避免在角极点截取窄条，把 \(b,c,\lambda\) 先限于各自的倍频壳。在去掉角项的 \(S_0\) 中 \(b,c\) 仍在变，可改用 \(l=\lambda/\sqrt{S_0}\)，固定 \(l,c\) 时 \(d\log\lambda/d\log b=O(b)\)。所以式 (5) 的导数估计和 \(D\) 的斜率下界不变。角项造成的带在 \(l\) 上宽度至多壳上界 \(O(h^{1/3})\) 乘 \(\sqrt{\eta/u}\)。对这条带直接使用未配对的壳界 \(O(1/(pa h))\)，结果仍满足式 (7) 乘径向长度。其余各项只作 \(\mathbf e\) 平均，没有这条边界误差。

最后对式 (7) 积 \(x\)，因 \(1/(xyL^{2/3})=u^{-1/3}(xy)^{-2/3}\)，所得界 \(O(u^{-1/3}(1+|\log u|))\) 覆盖第 3、4 节的对数和常数界。\(\lambda\) 的积分长度至多常数乘 \(\sqrt{\eta/u}\)，\(b,c\) 的壳数至多常数乘 \((1+|\log(\lambda^2u)|)^2\)。把 \(\lambda\) 换成 \(\sqrt{\eta/u}\) 乘一个有界的正变量，变量趋零时的对数平方可积。于是余下的 \(u\) 积分由 \(u^{-5/6}(1+|\log u|)^3\) 控制，证明式 (2) 的去限。这里用的是带符号的壳界，不是原始单点的绝对可积性断言。

## 6. 全核复核与剩余边界

[独立程序](../src/v8ds_check.py) 用 [v7 的稳定 REAL*16 探针](../src/v7ds_check.py) 计算五组射线，不用多项式留数替代原核。固定 \(\mathbf R=(3,4)/7\)，\(\mathbf n=(5,12)/13\)，\(\mathbf e=(8,-15)/17\)。先做四个 \(\mathbf e\) 方位，再对 \(\pm\mathbf n\) 平均，每个点均检查归一化前所有边。下表为 \(u=10^{-10}\) 的 \(bc\lambda^3{\cal K}\)，[全部记录](../results/v8ds_check.json) 含 \(10^{-2}\) 至 \(10^{-10}\) 五级、共 200 次全标号平均。

|区域|单点|四个相对方向|再配对胶子方向|
|---|---:|---:|---:|
|有序|\(2.021\,10^9\)|0.11948|0.097331|
|移动极点和真实极点同尺度|\(2.0741\,10^9\)|6009.3|1.0525|
|\(b=1.1\lambda^2u\)|\(2.074\,10^9\)|0.24093|0.24093|
|\(x=\sqrt u/3\)|29911|93.975|−0.60440|
|\(x=u/3\)，强制最小边|16.851|−0.74291|−0.74668|

第二行四方位平均在 \(u=10^{-6},10^{-8}\) 时已分别为 60.171、601.02。两级配对后值仍可随 \(u\) 变小而变大，与所给的可积界相容。这些点验证了需要处理的消项尺度，不能用来定渐近系数。

~~~bash
export PYTHONPATH="$PWD/build/lib:$PWD/src" OPENBLAS_NUM_THREADS=1
python src/v8ds.py
python src/v8ds_check.py
V8DS_FULL=1 python tests/v8ds_test.py -v
~~~

完整实核依赖 v5ad4 的编译配置。普通测试重算精确证书并检查保存射线。下一个独立问题是 \(Y\to0,\infty\) 与 \(u\to0\) 的联合角点。先在 \(Y\to0\) 置 \(\mathbf R=r\mathbf R_0,u=r^2u'\)。此时 \(s_{234}=O(\lambda r^2)\)，需把 \(W_5\) 的硬 \(O(b)\) 部分与 \(E_G(2)\) 一起展开。若只对原树和各反项分别取绝对值，\(W_5/\lambda=O(t+r^2)\) 会破坏本页的统一界。另一端还要处理胶子方向与软对总方向同向。两端以及 \(s_{34}\) 非最小的其他面未使用式 (2) 外推。

## 7. 独立解析检验，直接在软对静系做 \(M_0\) 的内角

在已经取出的极限泛函上，\(Y\to0,\infty\) 两端可以直接控制，无需给自旋项各自加解析调节。这里与第 2 节的真实核联合去限问题须区分。取 \(f=2z(1-z)\)。固定 \(Y,u\)，在软对静系取子粒子的单位矢量 \(\mathbf n\)，取负的两硬方向为 \(\mathbf a,\mathbf b\)。则
\[
 x=\frac{1+\mathbf a\cdot\mathbf n}2,\qquad
 \frac{\beta_3}{Y}=\frac{1+\mathbf b\cdot\mathbf n}2,\qquad
 \mathbf a\cdot\mathbf b=1-2u/Y.
\]
均匀的 \(dx\,d\varphi_e/(2\pi)\) 正好是 \(d\Omega_n/(4\pi)\)。令
\[
 \mathbf m=\frac{\mathbf a-\mathbf b}{2\sqrt{u/Y}},\quad
 \mathbf v=\frac{\mathbf a+Y\mathbf b}{1+Y},\qquad M=\mathbf m\cdot\mathbf n,\quad V_n=\mathbf v\cdot\mathbf n .
\]
直接通分，\(V\) 的天线因子与测量因子分别为
\[
 \frac{2(1-M^2)}{uY},\qquad
 \frac{2Y}{1+Y}-\frac{8uY M^2}{(1+Y)^3(1-V_n^2)} .
\]
又 \(H=4(x^2+(1-x)^2)/[u(1+Y-u)]\)。故对每一个 \(Y>0,0<u<Y\)，内角平均严格为负，
\[
 \boxed{
 \langle V-H\rangle=
 -\frac8{3(1+Y)(1+Y-u)}
 -\frac{16}{(1+Y)^3}\left\langle\frac{M^2(1-M^2)}{1-V_n^2}\right\rangle .}
 \tag{8}
\]
这两项可分别积分。在式 (2) 中 \(d^2\mathbf R/\pi\) 的径向部分为 \(dY\)。第一项给
\[
 -\frac{16}{3}\int_0^\infty\frac{\chi(Y)\,dY}{(1+Y)^{3/2}}
 \operatorname{arctanh}\sqrt{\frac{Y}{1+Y}} .
\]
取 \(\chi=1\)，代 \(Y=\sinh^2 t\) 分部积分即得 \(-16\pi/3\)。

第二项置
\[
 k=(1-Y)/(1+Y),\quad w=2\sqrt u/(1+Y),\quad
 h=|\mathbf v|=\sqrt{1-w^2},\quad c_*=\frac{k^2w^2}{(1-k^2)h^2}.
\]
\(c_*\) 是 \(\mathbf m,\mathbf v\) 的夹角余弦平方。令 \(I_j=\int_0^1 dt\,t^{2j}/(1-h^2t^2)\)，则 \(I_0=\operatorname{arctanh}(h)/h\)，\(I_j=(I_{j-1}-1/(2j-1))/h^2\)。绕 \(\mathbf v\) 积方位得到式 (8) 末项中的均值
\[
 F=c_*I_1+\tfrac12(1-c_*)(I_0-I_1)-c_*^2I_2
 -3c_*(1-c_*)(I_1-I_2)-\tfrac38(1-c_*)^2(I_0-2I_1+I_2).
\]
第二项对整个泛函的贡献是
\[
 -8\int_0^1dw\int_{-h}^h dk\ \chi((1-k)/(1+k)) F .
\]
因 \(0\le F\le I_0/4\)，积分绝对收敛。有界窗趋 1 时可取极限。令 \(w=\operatorname{sech}L,h=\tanh L,r=1/h\)，对 \(0\le k\le h\) 的 \(1,c_*,c_*^2\) 三个积分分别为
\[
 h,\qquad \frac{w^2}{h^2}(L-h),\qquad
 \frac{w^4}{h^4}\left(h+\frac{h}{2w^2}-\frac32 L\right).
\]
令 \(P=h\int_0^h F\,dk\)。[代数程序](../src/v8ds.py) 逐次消去最高 \(r\) 幂，得到
\[
 \operatorname{sech}L\ P=\operatorname{sech}L\,(5L^2/16-2/3)
 +\frac{d}{dL}[\operatorname{sech}L\ Q],\quad
 \begin{aligned}
 Q={}& L^2(-15r^7/16+15r^5/8-11r^3/8+3r/4)\\
 &+L(15r^6/8-25r^4/8+15r^2/8)-15r^5/16+5r^3/4-29r/48 .
 \end{aligned}
\]
\(Q=2L/3+O(L^2)\) 在零端，另一端 \(\operatorname{sech}L\ Q\to0\)。由 \(t=e^{2L}\) 的 Beta 积分，\(\int_{-\infty}^\infty e^{aL}\operatorname{sech}L\,dL=\pi/\cos(\pi a/2)\)。故第二项为 \(-16(5\pi^3/128-\pi/3)\)，与第一项相加恰为 \(-5\pi^3/8\)。此法独立于 v6ds 的二维卷积和维数解析延拓。[实积分](../src/v8ds_check.py) 改用 \(k=\cos\theta,w=\sin\theta\,t^4\) 在积分 \(k\) 之前计算，96、192 阶张量 Gauss 结果与闭式分别相差 \(2.72\,10^{-11}\)、\(4.45\,10^{-13}\) 以下。

另对 \((Y,u)=(0.38,0.16),(1.2,0.48),(7,1.7)\) 直接用光锥坐标积 \(V-H\)，无须先写成 \(\mathbf m,\mathbf v\) 的多项式。取分数方向 96 点 Gauss 和相对方位 192 点中点规则，和式 (8) 各差 \(3.87\,10^{-14},7.33\,10^{-15},3.75\,10^{-16}\) 以下。机读结果 M0_inner 列依次是 \(Y,u\)、直积、式 (8) 和绝对差，M0_quad 列依次是阶数、第一项解析值、第二项数值、总和及总和减闭式。

## 8. 去掉总方向窗所需的一条三共线恒等式

在 \(Y\to0\) 方向，固定 \(s_{12}=1\)，用 \(d\) 同时缩放 \(s_{23},s_{24},s_{34}\)，固定其正比值。记 \(h_i=s_{1i}\) 以及 \(A=1+h_3+h_4\)，则 \(s_{i5}=c h_i+O(\sqrt d)\)。这时 \(p_2,p_3,p_4\) 共线。对完整实树和天线按 \(d\) 提取最低次，在最低次代入上述共线关系，[triple()](../src/v8ds.py) 精确得到
\[
 [d^2 R_D]_0=\frac{b^2+c^2 A^2+2A(A+b+c A)}{8bc A}
 [d^2 B40i(2)]_0,\qquad
 [d^2 E40i(2)]_0=[d^2 B40i(2)]_0 .
\]
余下 27 组分母，通分后 2219、792 项，交叉乘积差为零。\(E30\,Q30\) 至多是 \(d^{-1}\)。故这里的 \(E_G(2)\) 首项给出三共线所需的实树极点。测量在并腿时合并，DAK2(5,3,4,2) 的两个中间系数均为 \(O(d)\)，输出趋于 \(5,2+3+4\)。此检验只对固定其它尺度成立。还需把次领 \(O(\sqrt d)\) 相对误差按反射配对、控制映射后共线和 \(b,c,\lambda\) 同时变化的余项。复算用 python src/v8ds.py。
