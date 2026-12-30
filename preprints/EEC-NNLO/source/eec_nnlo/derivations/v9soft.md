# 双软面从全迹到任意开角的积分

沿用 [CDR 约定](cdr_phase.md) 和 [八轮的标号](v8overlap.md)。这里取单位硬总质量，Born 归一，\(a=\alpha_s/(2\pi),\ h=1-\epsilon,\ F=C_F,\ N=C_A,\ f=T_F n_f\)。先对收敛域推导，再作亚纯延拓。

## 一、直接从五体迹求留数

用 \(s_{ij}=2p_i\cdot p_j\)，软腿 0、1 同比缩小，硬腿 2、3、4 中 g 是胶子，i、j 是夸克对。写
\[
 T_g=h\frac{2H(H+A+B)+h(A^2+B^2)-2\epsilon AB}{AB},
 \quad (H,A,B)=(s_{ij},s_{ig},s_{jg}).
\]
硬偶极子 \(d=IJ\) 遍历 ij、ig、jg，分别带 \(c_d=2F-N,N,N\)。置
\[
 H_d=s_{IJ},\quad u_i=s_{i0},\quad v_i=s_{i1},\quad U_i=u_i+v_i,\quad w=s_{01},
 \quad x=u_I/U_I,\quad y=u_J/U_J,\quad R=x+y-2xy.
\]
写 \(E_{d0}=H_d/(u_Iu_J)\)，\(E_{d1}\) 将 u 换 v。定义
\[
 L_s=\frac{H_d}w\left(\frac1{u_Iv_J}+\frac1{u_Jv_I}\right)-E_{d0}E_{d1},
\quad L_d=(1-R/2)L_s+h\frac{(x-y)^2}{w^2}-\frac{2H_d}{wU_IU_J},
\quad K_d=\frac{H_d}{wU_IU_J}-\frac{(x-y)^2}{w^2}.
\]
则 \(\sum_{S_5}/12\) 约定五体裸核的负四次齐次部是
\[
 \boxed{\frac F3\sum_g T_g\left[
 \frac12(\sum_d c_d E_{d0})(\sum_d c_d E_{d1})
 +\sum_d c_d(N L_d/2+ f K_d)\right]} .
\]
这里十个可能软对的重数已经在内，因为事件平均是 \(\sum_{S_5}/120\)。[程序](../src/v9soft.py) 给软软边权二，软硬边权一。每行保留分母权减四及以下的分子单项。按分母和维数幂合并，3213 行中未留下更强的项。随后每个分母仅取最低权项。与上式通分相减，所有[非空系数组](../results/v9soft.json)在自由不变量环中都得零，双迹列无贡献。结构还可比对 [Catani 与 Grazzini，hep-ph/9908523，式 110–112](https://arxiv.org/pdf/hep-ph/9908523#page=27)，这里使用二倍标积并已合并颜色守恒项。

## 二、选择延拓并解析积分

对独立项各自在所属偶极子的 Sudakov 坐标 \(q=\alpha p_I+\beta p_J+q_\perp\) 取 \(0<\alpha,\beta<\eta\)，对连通项只限制两腿总和的这两个分量。均用硬三体测量。单腿壳积分先积横向模长，得到
\[
 d\mu=\frac{2\pi}{\Phi_2}\frac{d^Dq\,\delta^+(q^2)}{(2\pi)^{D-1}}
 =H_d^h(\alpha\beta)^{-\epsilon}\,d\alpha d\beta\,
 \frac{d\Omega_{\rm norm}}{\mathrm B(h,h)} .
\]
因此单个 E 给 \(H_d^{-\epsilon}\eta^{-2\epsilon}/[\epsilon^2\mathrm B(h,h)]\)。连通项先拆总分量，两个分数 x、y 独立服从 Beta(h,h)。记 \(X=x(1-x),Y=y(1-y)\)，相对横向角余弦 t 权为 \((1-t^2)^{h-3/2}\)。定义
\[
 d_* =\frac{w}{H_d\alpha\beta}=R-2\sqrt{XY}\,t .
\]
以下平均先将 L、K 乘 \((H_d\alpha\beta)^2\)，总分量积分给出 \(H_d^{-2\epsilon}\eta^{-4\epsilon}/(4\epsilon^2)\)。

关键是换成软对总动量的横向模长与内部二体衰变。二体体积给 \(d_*^{h-1}\)，横向模长给 \((1-d_*)^{h-1}\)，故 \(d_*\) 也是 Beta(h,h)。固定 \(d_*=d'\)，x、y 是衰变球面两投影，夹角半正矢为 \(d'\)，因为软对静系下它等于 \(wH_d/(U_I U_J)\)。于是
\[
 P=\langle1/x\rangle=\frac{2h-1}{h-1},\quad
 \langle(x-y)^2\rangle=\frac{d'}{2h+1},\qquad
 J(d')=\langle1/(xy)\rangle=2P\,{}_2F_1(1,1;h;1-d').
\]
末式可从 [球面母函数](cdr_phase.md) 直接导出。对 \(x^{-1}y^{-1}\) 加常数参数 1 幂 \(2h-2\) 后 Feynman 合并，积分变量为 \(t,s\ge0,t+s\le1\)，被积式乘 \((1-t-s)^{2h-3}(1-t-s+d'ts)^{-h}\)。抽出 \((1-t)(1-s)\) 后按 \(1-d'\) 展开，逐项两次 Euler 积分即得上式。

由 \(R/(XY)=1/[x(1-y)]+1/[y(1-x)]\)，平均得 \(2J(1-d')\)。同理 \(1/(XY)\) 给 \(2[J(d')+J(1-d')]\)，\(R^2/(XY)\) 给 \(2J(1-d')-4P+4\)。故
\[
 \langle L\rangle_{d'}=\frac{1-d'}{d'}J(1-d')-2J(d')
 +\frac{2P-4+h/(2h+1)}{d'} .
\]
再做 Beta 积分。记 \(b=h-1=-\epsilon\)，
\[
 Z={}_3F_2(1,1,b;1+b,2+2b;1),\quad D_0=2PhZ/b.
\]
其中 \(D_0\) 来自第一项，第二项用无条件 x、y 独立性。得到
\[
 \boxed{\bar L=D_0+P\left(\frac h{2h+1}-4\right),\quad
 \bar K=\frac{2hP}{2h+1},\quad \bar L_s=2(D_0-P^2)}.
\]
[直接三维 Gauss–Jacobi 验证](../src/v9angular.py) 未用衰变换元。对 b=2、3、4，168 阶组相对尺度 \(1+|\mathrm{ref}|\) 的最大差分别约 \(1.87\,10^{-7},9.43\,10^{-11},1.52\,10^{-13}\)，只检验通用角核。

## 三、任意开角与有限项

令 \(c_\epsilon=e^{\gamma_E\epsilon}\Gamma(1-\epsilon)/\Gamma(2-2\epsilon)\)。用下式整体替换第一节方括号，再施加三体 Born 投影。
\[
 c_\epsilon^2\eta^{-4\epsilon}
 \left[\frac{(\sum_d c_d H_d^{-\epsilon})^2}{2\epsilon^4\mathrm B(h,h)^2}
 +\frac{\sum_d c_d H_d^{-2\epsilon}}{4\epsilon^2}
 (N\bar L/2+f\bar K)\right].
\]
[投影代码](../src/v9dipole.py) 在 [八轮第 5 节](v8overlap.md) 的循环 Gauss 函数中将 H、A、B 的相应指数分别平移。任意开角均适用，无须外部点拟合。为取有限项，写 \(P_n=n!/(1+2b)_n\)。用 \(\sum_{n\ge1}P_n/n=1/(2b)\) 和 \(P_n-P_{n+1}=2bP_n/(n+1+2b)\) 作部分分式得
\[
 Z=\frac{1+2b}{1+b}\left[1-b^2\sum_{n\ge1}\frac{P_n}{n(n+b)}\right],\qquad
 \sum_{n\ge1}\frac{P_n}{n(n+b)}
 =\zeta_2-5b\zeta_3+\frac{31}2 b^2\zeta_4+O(b^3).
\]
展开使用 \(\sum H_n/n^2=2\zeta_3\) 与 \(\sum(H_n^2,H_n^{(2)},H_n/n)/n^2=(17,7,5)\zeta_4/4\)。[九角表](../results/v9dipole.json) 给出 \(\eta=1\) 时负四至常数项，两组复圆系数提取核对。该有限项随延拓而变，未计其余反项，不能加到天线主表。

## 四、最高两极与颜色核对

令 \(S=2F+N,\ \ell=\sum c_d\ln H_d,\ \beta_0=(11N-4f)/3\)。取 \(\eta=1\) 后
\[
 \epsilon^2 c_\epsilon^2\bar L/8=1/4+11\epsilon/24+O(\epsilon^2),\qquad
 \epsilon^2 c_\epsilon^2\bar K/4=-\epsilon/6+O(\epsilon^2).
\]
在硬树乘子内，双软延拓贡献 \(S^2/2+NS/4\) 和 \(-(S+N/2)\ell+S\beta_0/8\)。余下三极采用强排序共线相干性。剥掉一个软端点重叠后，两种同类劈裂的半核减 \(1/X\) 分别为 \(-3/2-\epsilon/2,-2+X\)，异味半核为 \(1-2X/h\)。带负号积分记 \(c_q=3F/2,c_g=11N/6,c_p=-2f/3\)。一次正则劈裂与一次软共线辐射给
\[
 S(2c_q+c_g+c_p)+[N(2c_q+c_g)+(2F-N)c_p]/2 .
\]
第二项因软角小于劈裂角时母腿换成两个子腿的 Casimir 和，两个共线角的对数测度对称，排序给一半。角度同阶部分少一个独立角对数，此论证只用于最高两极。乘回全维三体树及测度的一次项后，[符号核对](../results/v9angular.json) 和既有 RV、VV 各色相消，双软部分九角最大缩放差 \(3.64\,10^{-25}\)。强排序补项没有替代所有重叠减除的直接积分，负二次、负一次和物理有限部仍须另算。
