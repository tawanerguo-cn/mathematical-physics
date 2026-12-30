# D5 的外方向和 345 三共线

承接 [v8ds](v8ds.md)，沿用同一 Born 归一化、D 剥色、真实最小边 \(s_{34}\)、修正的 \(E_G\) 标签、四次序平均、平方根开关和 \(f(z)=z(1-z)\phi(z)\) 光滑测试。\(p_1=P,p_2=J,2P\cdot J=1\)，\(b=s_{15},c=s_{25}\)，考虑 \(c,b/c\) 小的硬角点，另一角点交换 1、2。把 \(Y=s_{2,(34)}/s_{1,(34)}\) 的两端分开。本轮结果有两种不同的适用范围。

* 在 \(Y\downarrow0\)，次级对趋向与胶子相反的硬轴。第 1 至 5 节给出双软区 \(\lambda/c\) 小、全内角的壳估计，可在提取 \(\sqrt\eta\log^2(1/\eta)\) 时放开这个方向。要对真实角和移动极点作联合积分，配对后的单点仍可很大。
* 在 \(Y\uparrow\infty\)，次级对与胶子靠近同一硬轴。第 6 节直接从全实树抽出另一个未分辨面 \(3\parallel4\parallel5\)，验证了固定母动量时的二阶留数抵消，给出为何必须绕整个簇旋转的例子。该侧还缺内外尺度联合的统一界。本轮仍不能把取序系数 \(-25\pi^3/384\) 用作全部 D5 的切截外推。

## 1. \(234\) 区的壳与角变量

置 \(Y=h=r^2,\ u=hU\)，角变量为
\[
 \begin{aligned}
 p_i&=\lambda(x_i J+r\mathbf k_i+r^2 B_iP),\quad
 x_3=x,\ x_4=y=1-x,\quad B_i=|\mathbf k_i|^2/x_i,\\
 \mathbf k_3&=x\mathbf R+\sqrt{xyU}\,\mathbf e,\qquad
 \mathbf k_4=y\mathbf R-\sqrt{xyU}\,\mathbf e,\qquad |\mathbf R|^2=1-U,\\
 p_5&=cP+bJ+\sqrt{bc}\mathbf n,\quad
 \rho=\lambda/c,\quad t=b/\lambda,\quad\tau=b/c=t\rho,\quad R_g=\sqrt{t/\rho},\\
 \gamma_i&=s_{5i}/(c\lambda)=x_i-2r\sqrt\tau\,\mathbf n\cdot\mathbf k_i+\tau h B_i .
 \end{aligned}
\]
粗体表示横向分量。径向上界为 \(\lambda^2 hU<\eta S\)，\(S\) 是归一化前总质量平方。最小边条件给
\[
 t\ge\lambda hU,\qquad \gamma_i\ge\rho hU,\qquad x_i\ge\lambda hU,\qquad B_i\ge\lambda U .
 \tag{1}
\]
角测度乘 \(d\lambda\) 等于 \(h\,dh\,dU\,dx\,d\lambda\) 乘单位角均值。下面估计
\(K=bc\lambda^3{\cal K}\)，\({\cal K}\) 是 v8ds 的实际减除后核。对 \(b,c\) 的倍频壳用 \(d\log b\,d\log c\) 积分。角平均包含 \(\mathbf e\) 的四个四分之一周像以及 \(\mathbf n,-\mathbf n\)，尖锐切截逐像判断。每个壳不必单独保持原始天线相空间的旋转对称，以上只是在原始变量上重排。

记 \(\xi=\min(x,y)\)，取足够大的固定 \(K_0,K_1\)。分为
\[
 \begin{array}{lll}
 \mathrm I &: \xi>K_0 U,& L=\sqrt{U/(xy)}\ll1,\\
 \mathrm {II}&: K_1 hU<\xi\le K_0 U,& e=\xi/U,\quad \omega=\sqrt{h/e},\\
 \mathrm {III}&: \xi\le K_1 hU.&
 \end{array}
\]
I 区记 \(e=1,\omega=r\)。I、II 区 \(\gamma_i\asymp x_i\)，提取 \(x_i\) 后关于有符号 \(\omega\) 解析，\(\omega\mapsto-\omega\) 等效于反转 \(\mathbf n\)。两区的 (1) 与 \(\mathbf n\) 无关。I 区的 (1) 也不含 \(\mathbf e\)。取 \(h\) 小，III 区的较小腿写成 \(q_i=hU\widehat q_i\)，则 \(2\widehat q_i\cdot q_j=1\)，\(\widehat q_i\) 的能量上下有正界。\(q_i=p_i/\lambda\)。

所用额外权按 \((12,13,14,15,23,24,25,34,35,45)\) 排列，以下取小腿为 3。E、B 表示 E40i、B40i，列为约去公共因子后的最低阶。

|权|用途|RR|E、B 取硬 1|E、B 取硬 2|
|---|---|---:|---:|---:|
|0000110100|\(h\) 趋零|−2|−2|−2|
|0100110110|\(h\) 与 \(\xi/U\) 同降|−2|−1|−2|
|0100100110|一腿总能量|−1|−1|−1|
|0111000111|另一轴四腿成簇|−3|−2|−2|

[代数程序](../src/v9ds.py) 对所有实际 RR 分母检验与 v7ds 有序、非有序权同时取最低项，[机读结果](../results/v9ds.json) 也包括交换后的另一端。例如 II 区取第二行的 \(e\)、第三行的 \(U\) 和第一行的 \(h/e\)，故实树最多给 \(h^{-2}U^{-1}\)，不额外带 \(1/e\)。E、B 的和分母只有各自的两条三体质量与总四体质量。提取这些单项式后它们有正下界。显式单边分母除 \(s_{34}\) 外只需要 \(b,c,\gamma_i\) 的下界。对硬 1 的第一行还可改进一次，因为双极点分子在 \(\gamma_i=x_i\) 时本身及横向一阶为零，见 v8ds 式 (1)。

## 2. 真实树和四体天线

### 2.1 非移动的极点

先考察 RR 与 \(E_G,E_A\)。只列相对于 v8ds 的新估计。I、II 区提出 \(h^{-2}U^{-1}\)，有界的余因子含至多两阶 \(\omega\) 导数。I 区还可再取至多两阶 \(L\) 导数，此处先把显式 \(U^{-2}\) 在共线面用分子零次和一次为零的恒等式约去一阶。此说法对树及天线的有理因子直接来自上表和 v8ds 第 3.1 节。非有序侧 \(t/\rho\) 乘的行列式平方还带 \(\tau\)，有序侧 \(\Delta=1/t\) 趋零时先减掉共同的双软硬测量项再除以 \(\Delta\)。因此不存在额外正幂的 \(t\)。这里双软恒等式对任意原始软动量成立。固定 \(\gamma_i\) 与其它方向比，只对软尺度作差分，可避开对 \(\sqrt\tau\) 的导数。

在 \(\omega=0\) 时，\(p_{3,4}\) 与 2 严格共线。\(h^2\) 系数的角无关消项由 [v8ds 第 8 节](v8ds.md) 的 234 留数给出。即 RR 硬首项与 \(E_G(2)\) 相消，而 \(E_A(2)\)、\(E_G(1),E_A(1)\) 的该系数为零。此处 \(E30\,Q30\) 最多含 \(h^{-1}\)。用 \(\pm\mathbf n\) 消去奇次后，II 区的界为
\[
 \frac{C\omega^2}{h^2 U}=\frac{C}{h U e}.
 \tag{2}
\]
I 区先得 \(C/(hU)\)，然后与第 3 节一起按真实 \(\mathbf e\) 方位消去 \(L^0,L^1\) 项，得到 \(C/(hxy)\)。这里 \(L^0\) 的消项需要真实 34 留数，只有 234 留数不足以完成这一步。

### 2.2 关于映射的细节

硬 1 的两种映射只需有界余因子和 I 区的 \(L\) 导数，因为其 \(h^{-2}\) 项已消失。v8ds 第 3.2 节的估计仍适用，\(\mathbf k_i\) 乘 \(r\) 后更小，胶子能量下界来自簇质量或大横向位移。硬 2 的两个映射中，令 \(g\) 为三体胶子。此时簇质量为 \(\asymp c\)。用光锥分量 \(g=\beta_gP+\alpha_gJ+\mathbf g_\perp\) 避免两大系数相减。有
\[
 \beta_g\asymp c,\qquad \alpha_g=|\mathbf g_\perp|^2/\beta_g,\qquad
 \mathbf g_\perp=\sqrt{bc}\mathbf n+O(\sqrt{\lambda c}+\rho\sqrt{bc}) .
\]
此界中的 \(O(\sqrt{\lambda c})\) 对有序侧取差分时须分开看，\(E_A(2)\) 只需能量下界，\(E_G(2)\) 的修正实际为 \(O(\lambda r+\rho\sqrt{bc})\)。只有后者需要共同硬首项的抵消。

* \(E_G(2)\) 的 DAK2 输入是 \((\lambda c\gamma_3,\lambda c\gamma_4,\lambda h B_3,\lambda h B_4,\lambda^2h U,c)\)。其 \(r_1,r_2\) 在 \([0,1]\)，含 \(hB_i/(c\gamma_i+hB_i)\) 一类因子。当 \(h/c\) 变化时，不能按 \(h/c\) 作 Taylor。固定这类有界比值，仅对反转 \(\mathbf n\) 产生的 \(\gamma_i-x_i\) 展开。对 \(L\) 求导时 I 区 \(B_i/x_i\asymp1\)，相对导数有界。由 DAK2，首硬系数与 1 相差 \(O(\rho h)\)，对 \(\mathbf n\) 的横向奇项至多线性。更精确地，首系数分子相减后含 \(\lambda h B_i(1-r_i)\)，故还可用 \(O(\lambda)\)。于是 \(\beta_g-c=O(\lambda h)\)，\(\mathbf g_\perp\) 附加项有界于 \(O(\lambda r+\rho h\sqrt{bc})\)。这些估计给 \(cTW_3\) 的偶部与 \(h=0\) 的差 \(O(\rho h/e)\)，必要时先用 \(\lambda=\Delta b\)。共同硬测量的 \(\Delta\) 差分也保持式 (2) 的 \(h/e\) 收益。五体测量的软硬对可直接以 \(x_i+h B_i\) 作能量因子，\(h B_i/x_i\lesssim h/e\)。在 \(h=0\) 时须合并 2、3、4 后再与三体值比较。
* \(E_A(2)\) 的输入记 \((A,B,C,D,E,F)=(c,\lambda h B_4,\lambda c\gamma_3,\lambda^2 hU,\lambda c\gamma_4,\lambda h B_3)\)。II 区只用 \(|TW_3|\lesssim1/c\)。I 区 \(B_i\asymp x_i\)，\(r_1=O(\lambda),\ r_2=O(\lambda U/y)\)。根号 \(\rho_{\rm map}\) 可很大，但 \(\rho_{\rm map}-1=O(\min(\lambda c/h,\sqrt{\lambda c/h}))\)。这是把两组二次式代入 DAK2 的直接界，\(D/F=O(\lambda U/x)\)，并用 \((AD-BC)^2\lesssim(FE)^2+FE(AD+BC)\)。若末系数为 \(z\)，则
\[
 |z|\lambda x\lesssim \frac{c}{h+c}(\rho_{\rm map}-1+\lambda).
\]
因此 \(|z|\lambda h B_3=O(\lambda c)\)，\(|z|\lambda r|\mathbf k_3|=O(\sqrt{\lambda c})\)。\(\beta_g=c+O(\lambda c+\lambda h)\)，从而胶子能量下界成立。这些界也适用于前两阶 \(L\) 导数，因 \(U=xyL^2\)，\(B_i/x_i,\gamma_i/x_i\) 在正紧区，且根号平方中的主增强项为 \(4r_1(1-r_1)AC/[F(A+B+C+D+E+F)]\asymp\lambda c/h\)，其余项在小 \(L\) 时为受控修正。这里用到 \(E_A(2)\) 自身只含 \(h^{-1}\)，无须对一个变大的根号直接作 \(r\) Taylor。

III 区只需 \(O(1/(h^2U))\) 的 \(\epsilon=\xi/(hU)\) 平均界。非有序侧 \(\epsilon\gtrsim\rho\)。有序侧可按 v7ds 第 8 节用胶子投影 \(\epsilon'=\gamma_i/(hU)\)，较小腿 \(\widehat q_i\) 能量有正下界。上表第二、三行配合 v8ds 小分数权。唯一需要单独留意的是 \(s_{234}\)，它的尺度为 \(\lambda h\)，有正下界的余因子为 \(1+\lambda U\)。v7ds 第 8.2 节的端点消项不需要这个质量和在 \(\lambda\) 上有正下界。把 \(s_{23}+s_{24}\) 除以 \(\lambda h\) 后，替换较小腿为与 5 共线的动量时，变化至多 \(O(U\sqrt{\epsilon'})\)。其它项仍按 \(O(\sqrt{\epsilon'/\tau})\) 控制。剩下 \(1/\sqrt{\epsilon'}\) 的端点可积。此区无需奇偶配对，\(dx\) 的 \(hU\) 正好提供一次所需的抑制。

## 3. 先合并 34 的移动极点

在 DAK(5,4,3) 后的实际输入上写
\[
 \mathbf v=\mathbf g_\perp/\lambda,\quad \mathbf w=\mathbf s_\perp/(\lambda r),\quad
 C=s_{2g},\quad Z=s_{1s}/\lambda,\quad
 q=s_{2s}=\lambda h|\mathbf w|^2/Z,\quad E=s_{1g}=\lambda^2|\mathbf v|^2/C.
\]
有 \(C\asymp c, Z\asymp1,s_{gs}\asymp c\lambda\)。I、II 区中
\[
 |\mathbf v-R_g\mathbf n|\lesssim \rho h U R_g+\rho h r U/\sqrt e,
 \qquad |\mathbf w-\mathbf R|\lesssim\sqrt\tau r U+\rho h U/\sqrt e .
 \tag{3}
\]
这是 \(x_{\rm map}-1=O(\rho hU),\ y_{\rm map}=O(\rho hU/y),\ z_{\rm map}=O(\rho hU/x)\) 的直接结果。III 区第二项可用 \(O(\sqrt\rho r U)\) 作为 \(\mathbf w\) 的误差，较小腿的首映射系数最多加强至常数。对 \(\mathbf R\) 求导仍是小修正，在 \(|\mathbf R|<1/2\) 作此换元即足够。为看清 III 区的导数，可固定较小腿的光锥和横向坐标，改变大腿。较小腿的投影不变，\(u\) 的相对导数有界，较大腿的投影有正下界。局部测度用 \(d^2\mathbf R\)，不把 \(U=1-|\mathbf R|^2\) 另当独立变量。

### 3.1 \(t\ge h\) 的一次奇项

把与 2 相邻的 \(A40\) 和相应 C(2) 迭代先组合，写
\[
 N=E C q\left[A40W_4-sd_C(TW_3)_C\right].
\]
除有界余因子外，进入 \(K\) 时是 \((b/E)N/(h^2 U|\mathbf w|^2)\)。在此区 \(R_g\ge r/\sqrt\rho\)，故 \(E\asymp b\)。把 \(\boldsymbol\ell=r\mathbf w\) 当作变量，末次 DAK(g,s,2) 的 \(y_C=q/(q+s_{gs})\) 暂取任意固定 \([0,1]\) 值。则
\[
 N=\mathbf A\cdot\boldsymbol\ell+O(|\boldsymbol\ell|^2),\qquad |\mathbf A|\lesssim1.
 \tag{4}
\]
理由是 [v6ds 第 1 节](v6ds.md) 的实际角留数给 \(N(0)=0\)。余下分母为 \(s_{1gs}\asymp b+\lambda,s_{2gs}\asymp c,s_{gs}\asymp c\lambda\) 与有正下界的硬质量。抽出齐次因子后对 \(\boldsymbol\ell\) 可取两次导数。末次映射第一输出胶子横向为 \(x_C\mathbf g_\perp+y_C\lambda\boldsymbol\ell\)，\(x_C-1=O(q/C)\)，\(\beta\) 分量为 \(x_CC+y_Cq\)，故做 \(cTW_3\) 的导数不需对 \(q/(q+s_{gs})\) 求导。在有序区将 \(N/t\) 对 \(\Delta=\lambda/b\) 在实际 \(g,s/\lambda\) 上作差分。\(\Delta=0\) 的软项为零，对任意 \(y_C\) 都成立。于是 \(N\) 的两阶角导数在 \(t\to\infty\) 时仍有界。该证明对 \(y_C\) 的一个附加导数同样成立。\(\mathbf A\) 在横平面上只可能沿实际 \(\mathbf g_\perp\)，因为这是余下唯一的横向矢量。D(1) 部分本身带 \(q\)，直接估计给 \(O(1/(hU))\)。反射序中不含 \(1/q\) 的项也只要一次 \(1/(hU)\) 界，按 v7ds 的有序区软差分或非有序区直接计幂即可。

恢复 \(y_C\) 后，当 \(\mathbf n\) 反号，式 (4) 的线性项应成对计算。\(\mathbf w\) 的两个实际中心相对 \(\mathbf R\) 的偏差由 (3) 控制在 \(O(\omega)\)。\(\mathbf v/R_g\) 相对 \(\mathbf n\) 的误差及 \(C/c,Z\) 的角变化也是 \(O(\omega)\)。对 \(|\mathbf R|\) 大于足够大常数倍 \(\omega\) 的部分，\(y_C\) 与把 \(\mathbf w\) 换成 \(\mathbf R\) 后的值相差 \(O(\omega/|\mathbf R|)\)，分母 \(h|\mathbf R|^2+c\) 的相对变化给这一界。其它参数变化由 (3) 和 \(\gamma_i/x_i\) 的变化控制。于是两个像线性项的半和除以 \(|\mathbf w|^2\) 后至多
\[
 C r\omega/|\mathbf R|^2 .
\]
这里使用了 \(\mathbf A\) 在反射后的主部变号，包含 \(G30\) 及平滑相空间余因子。对半径 \(O(\omega)\) 的盘，每个像在自己的实际坐标下有 \(Cr/|\mathbf w|\) 界，积分为 \(O(r\omega)\)。盘外多一个 \(1+|\log\omega|\)。因此 II 区按 \(dU\) 局部平均后只需式 (2) 乘一个对数。III 区用 \(1/|\mathbf w|\) 原始界即可。I 区 \(|\mathbf R|\) 离零，以上比较还可取两次 \(L\) 导数。式 (3) 的 \(U=xyL^2\) 先保留此因子再求导，\(L\) 导数不会使 \(1/\sqrt e\) 变大，因为此区 \(e=1\)。

### 3.2 \(t<h\) 和两条移动共线

这里 \(W_4/\lambda=O(h)\)。令 \(V_g=R_g/r\)，\(\mathbf V=\mathbf v/r\)。在 \(|\mathbf V|\le3\) 把 D(1) 补回，得到
\[
 |E C q\,[A40W_4-sd_C(TW_3)_C-sd_D(TW_3)_D]|
 \lesssim h |\mathbf V|\,|\mathbf w|.
\]
这是 [v7ds 第 3 节](v7ds.md) 的两次一次差分，具体缩放如下。\(E/\lambda=\rho h |\mathbf V|^2/(C/c),q/\lambda=h|\mathbf w|^2/Z\)，硬比和质量和分母均有界。\(W_4/(\lambda h)\) 在此域有界光滑，因各对或同向到 \(O(r)\)，或反向到 \(O(r)\)，含胶子的偏角是 \(O(\rho r|\mathbf V|)\)。末次 C(2) 胶子能量有 \(c\) 下界，末次 D(1) 正光锥分量有 \(\lambda\) 下界。C(2) 的 \(sd_C\) 项抽去 \(1/q\) 后随 \(E\) 给一个 \(h\)，D(1) 随 \(q\) 给一个 \(h\)。末次两个 \(y\) 独立处理，分别在 \(\mathbf V=0\) 和 \(\mathbf w=0\) 精确并腿。这样对两角坐标的混合导数也保留 \(h\) 因子。\(|\mathbf V|>3\) 时只需 \(O(h|\mathbf w|)\)。\(E/\lambda\lesssim h\)，末次 D(1) 在此区用绝对界。

所以按 \(d\log b\,d\varphi_n\) 和 \(d^2\mathbf R\) 积分后，整组有 \(O(1/(hU))\) 界。小 \(V_g\) 时用 \(d^2(V_g\mathbf n)/V_g^2\) 抵消 \(b/E\) 的分子，再积分 \(1/(|\mathbf V||\mathbf w|)\)，两个二维中心均可积。联合 Jacobian 的证明可由 (3) 看出，\(\mathbf V-V_g\mathbf n=O(\rho h U V_g+\rho h U/\sqrt e)\)，\(\mathbf w+\mathbf V=\mathbf R+V_g\mathbf n\)。III 区固定小腿改大腿的同一证明给至多 \(O(\sqrt\rho r)\) 的系数修正。

I 区要补上 \(U\to0\) 的消项。先把 \(\mathbf V\) 与 \(V_g\mathbf n\) 比较，平移误差 \(O(\rho h U)\) 在小 \(V_g\) 的壳按 v8ds 第 3.3 节积分，另有相对误差 \(O(\rho h U)\)。大 \(V_g\) 时只需相对误差。\(\mathbf w\) 与 \(\mathbf R\) 的差也带 \(U\)。故这些替换在恢复 \(1/(hU)\) 之前只给 \(O(U)\) 壳误差。其余因子可按 \(L\) 做两阶展开。由此与第 2 节合并后在 I 区得到 \(1/(hxy)\)。

### 3.3 锐切边界

上述 \(\mathbf n\) 配对只用于 I、II 区。\(S=S_0-2\lambda c r\sqrt\tau\,\mathbf n\cdot\mathbf R\)，其中 \(S_0\) 只依赖 \(b,c,\lambda,h,U\)。两像径向上界的相对差为 \(O(\lambda c r\sqrt\tau)\)。在此边带用一次未配对的 \(O(\omega)\) 余项或式 (4) 的一次项，新增的 \(O(r)\) 宽度恢复式 (2) 的幂。在 I 区这一步在真实 \(\mathbf e\) 平均以后做，因 \(S\) 不含 \(\mathbf e\)。必要时按 v8ds 第 5.3 节改用 \(\lambda/\sqrt{S_0}\)，角坐标和位移对数斜率的修正都是小量。

## 4. 先消去 5 时的平移

这里要控制 \(A30(B40W_4-E30\,TW_3)\)。使用 [v7ds 式 (5)](v7ds.md) 及 [v8ds 式 (4)](v8ds.md) 的实际斜率坐标。先消去 5 的腿以 4 为例，\(p=x_3,a=x_4\)，\(K'\) 是首次 DAK 的第二输出，\(j=2p_3\cdot K'/\lambda^2\)。以下用 \(B',C'\) 表示映射后两条硬线分别与次级对的总边。

### 4.1 远离平移碰撞

从 2 消去 5 时，\(K'\) 仍在胶子附近。的确，DAK 的三边为 \((c,\lambda c\gamma_4,\lambda h B_4)\)，\(h B_4\ge\lambda hU\)。即便 \(hB_4\) 很小，根号的增量在乘 \(hB_4\) 后仍为 \(O(\lambda c\gamma_4^2)\)。因而 \(2J\cdot K'\asymp c\)，相对 \(P\) 的偏角至多常数乘 \(\sqrt\tau+\sqrt\rho\)。I、II 区 \(hB_i/x_i\lesssim1\)，故 \(j\asymp p/\rho\)，\(bc\,A30\lesssim t/a\)。III 区用 v8ds 第 4 节的 \(\epsilon\gtrsim\rho\) 或有序侧的胶子投影。若较小腿是旁观腿且与 \(P\) 方向很近，还需用 v7ds 第 7.3 节的横动量细界。当 \(t\) 小，\(|\mathbf K'_\perp|/\sqrt{\lambda c}\lesssim\sqrt t+\sqrt\rho+\sqrt c\)，小于 \(\sqrt{\epsilon/\rho}\) 的固定小倍数。沿胶子轴则去掉 \(\sqrt t\)。

从 1 消去 5 的有序区 \(t\ge\delta\) 用 v7ds 第 8.4 节，I、II 区 \(j\asymp p/\rho\)，\(K'\) 与 2 的边至少为常数乘 \(c\)。因为 \(\gamma_i/x_i\) 有正上下界、\(hB_i/x_i\lesssim1\)，该处对 \(s_{3K'}\) 的证明不要求软腿离开 2。两种次序在 I、II 区合计只需 \(O(1/(xy))\) 界。III 区的小腿 \(hU\widehat q_i\) 用 v8ds 第 4 节把其 \(u\) 换成 \(hU\)。接缝中 \(j\asymp hU|\mathbf l|^2\) 需自旋配对，但 \(C'\asymp c\) 不受 \(h\) 抑制。因此 \(d\epsilon\) 与实际角的平均在 III 区至多 \(O(1/(hU))\)。

### 4.2 非有序的实际共线面

从 1 消去 5 且 \(t\le\delta\)。令 \(A=2P\cdot K'/\lambda\)，DAK 的末系数为 \(Z'\)。精确式为
\[
 \mathbf g=\frac{(1-Z')a}A r\left(\frac{\mathbf k_4}a-\frac{\mathbf k_3}p\right)
 +\frac{d_4}A\left(\mathbf n-\sqrt\tau r\frac{\mathbf k_3}p\right),\qquad
 j=pA|\mathbf g|^2,\quad
 d_4=\frac{R_gt}{t+c\gamma_4},\quad A=(1-Z')a+\frac{t^2}{t+c\gamma_4}.
\]
若 \(t\gg a\)，则 \(j\asymp1/\rho\)，\(bc\,A30\lesssim1+t/a\)，乘 \(1/j\) 后足够。其它情形 \(bc\,A30\lesssim1\)。在 II、III 区只需处理 \(j\ll hU\)。这要求
\[
 d_4\asymp\sqrt{hUa/p},\qquad
 \sqrt{ct/a}\gtrsim\sqrt{\lambda hU/p}.
\]
故开关打开。以 \(\mathbf l=\sqrt{pA/(hU)}\,\mathbf g\) 作 \(d\log b\,d\varphi_n\) 的局部坐标，其 Jacobian 界与 v8ds 第 4 节相同。具体地，若较小腿被平移，\(t/a\) 必小，否则 \(d_4\gtrsim\sqrt{a/\rho}\) 与上式矛盾。若较小腿被保留，\(t/a\) 已小。\(\sqrt\tau r|\mathbf k_3|/p\lesssim\sqrt\delta\) 用于保证位移方向的导数不退化。自旋界给
\[
 \frac{C}{\sqrt{(C'/\lambda)j}}
 \lesssim \frac{C}{h\sqrt{B_3 U}|\mathbf l|}.
\]
小 \(j\) 时第二次映射要用的 \(\lambda j/p\lesssim c|\mathbf l|^2\) 由 (1) 和 \(p\gtrsim\rho hU\) 得到。对 \(B_3^{-1/2}\)，在固定 \(x,U\) 的角零点不能声称一致有界。可用 \(B_3=|\sqrt x\mathbf R+\sqrt{y U}\mathbf e|^2\) 联合积分。当 \(U\) 小且 \(p\) 小时，取 \(p=eU\)，零点在 \(e=1\) 附近，\(B_3/U\) 是非退化二维范数平方。当 \(U\) 离零，使用 \(d^2\mathbf R\) 在 \(p\) 大时处理 \(\mathbf R=0\) 邻域即可。\(p\) 小时 \(B_3\) 已有正下界。故 II 区的 \(dx\) 与实际角平均后至多 \(O(1/h)\)，III 区也被第 2 节的粗界覆盖。

### 4.3 \(U\to0\) 的奇项

I 区定义
\[
 D=\frac{R_gt}{ra(t+ca)},\qquad H=L+D .
\]
若 \(D\) 有固定正下界而 \(L\) 足够小，\(j\gtrsim hpaD^2\) 即可。若 \(H\ll1\)，则
\[
 t/a\lesssim(hD^2)^{1/3},\qquad
 \mathbf g/r=-L\mathbf e+D\mathbf n+O(H^{4/3}).
\]
对 \(\log b,\varphi_n\) 的导数亦如此。\(B'\asymp\lambda,C'\asymp\lambda h\)，\(j\asymp hpa|\mathbf g/r|^2\)。旋转的开关由 (1) 及
\[
 \lambda hpaD^2/\sqrt{ct/a}=p\sqrt{ct/a}\,[t/(t+ca)]^2
\]
保证。式 (5) 的自旋估计此时有额外的 \(h^{-1}\)。需要的是 v8ds 式 (6) 中的奇性仍保持。将实际横向斜率差坐标换成 \(\mathbf g/r\)，再把 \(C',\sigma,W_4\) 分别除以 \(\lambda h,\lambda^2 h,\lambda h\)，把 \(B'\) 除以 \(\lambda\)。这些对象的径向 Taylor 系数一致有界。尤其 \(W_4/(\lambda h)\) 的界是由于两条映射软腿相对 \(J\) 的夹角为 \(O(r)\)，任一软硬测量的 \(f\) 在两端为零。旋转先去静系再转回。在静系中每条腿相对对轴的角距离为 \(O(r|\mathbf g/r|)\)，另一软腿分数趋零时亦可逐腿估计。该旋转保持能量且是轴的光滑函数，转回的速度有界。故转回后横向分量对各自的 \(\lambda x_i r\) 归一化仍光滑。迭代映射 \(\sigma/B'=O(\lambda hpa|\mathbf g/r|^2)\)，相邻真实分数归一化后也无新极点。按 v8ds 第 5.1 节对有符号径向变量展开，\(j\) 乘缩放差的零次消失，一次仍为奇项。对两个反转像的切向参数比较时，进入归一化软角的外部反冲至多 \(O(\sqrt\tau)\) 或 \(O(D)\)，因为恢复到原始轴后共同偏角在 \(\mathbf g=0\) 时精确为零。其余分数只出现自身尺度上的相对变化。于是 v8ds 第 5.2 节的壳换元逐字以 \(\mathbf g/r\) 代 \(\mathbf g\) 给
\[
 \left|\langle K_{A30}\rangle_{\rm shell}\right|
 \lesssim \frac{1+|\log L|}{hxyL^{2/3}} .
 \tag{5}
\]
这里没有对移动极点作逐点的绝对值消去。

## 5. 在这一侧解除方向窗

按 \(x\) 积分，II 区的 \(1/e\) 只给 \(1+|\log h|\)。III 区的 \(hU\) 测度抵消 \(1/(h^2 U)\) 中的一部分。I 区由式 (5) 留下 \(U^{-1/3}\) 及对数。所有 \(U\) 接近 1 的实际角估计已按 \(d^2\mathbf R\) 作局部平均。若需统一壳参数，可把 \(U\) 分成 \(U>1/2\) 和 \(U\le1/2\) 的倍频壳，在前者固定 \(\lambda\) 上界的量级即可。锐切的反射边带按照第 3.3 节处理。第 4.3 节的对数位移和 v8ds 第 5.3 节相同。壳总数至多为常数乘 \((1+|\log(\lambda^2hU)|)^2\)。因
\[
 h\,dh\,dU\ \frac{\sqrt\eta}{\sqrt{hU}}\ \frac{U^{-1/3}}{h}
 =\sqrt\eta\,\frac{dh\,dU}{\sqrt h\,U^{5/6}},
\]
得到这一侧的带符号尾界
\[
 \limsup_{\eta\downarrow0}
 \frac{|D_{Y<h_0}(\eta)|}{\sqrt\eta\log^2(1/\eta)}
 \lesssim \sqrt{h_0}\,(1+|\log h_0|)^3.
\]
同一证明可在 \(h_0\) 附近使用平滑窗。故 v8ds 式 (2) 允许 \(\chi\) 延至 \(Y=0\)，仍需在 \(Y\) 大时截断。这里的 \(D\) 仅指上述硬角点、次级对比胶子软且 34 是真实最小边的积分。本推导使用的是分析估计，程序直接证明的是有理留数和计幂恒等式。尤其取 \(1-U\sim h\) 的单条射线不能检验整个尾界。

## 6. 另一轴的 345 留数

### 6.1 为什么会出现新面

令 \(h=1/Y\)，改用 \(2J\cdot(q_3+q_4)=1\) 归一化。上文坐标交换 \(P,J\)，胶子仍靠近 1。于是
\[
 s_{i5}=\lambda c h x_i
 \left|\mathbf k_i/x_i-\sqrt{\tau/h}\,\mathbf n\right|^2.
\]
在 \(\tau/h\sim1\)，总方向 \(\mathbf R\) 可以与胶子对齐。此时 \(s_{35},s_{45}\) 可以和 \(s_{34}\) 同时趋零，整个 \(345\) 簇的劈裂母粒子是胶子。绕 34 自转不能消掉母胶子的自旋关联。以下独立做这个面的一般留数，不假设 34 双软。

### 6.2 全实树的投影

用齐次性取 \(s_{25}=1\)，\(a=s_{12},b=s_{15},y=s_{23},Y'=s_{24}\)。置
\[
 s_{34}=d u,\quad s_{35}=d z,\quad s_{45}=d Z,\qquad d\to0^+ ,
\]
其余硬量和三个正比值固定。沿 5、2 作分解，
\[
 p_3=y p_5+d z p_2+\sqrt d\,\mathbf k_3,\qquad
 p_4=Y'p_5+d Z p_2+\sqrt d\,\mathbf k_4 .
\]
取垂直于 5、2 的共同方位旋转。\(|\mathbf k_3|^2=yz,|\mathbf k_4|^2=Y'Z, 2\mathbf k_3\cdot\mathbf k_4=yZ+Y'z-u\)，硬横向矢量长度平方 \(ab\)。写
\[
 s_{13}=by+\sqrt d L_3+d a z,\qquad
 s_{14}=bY'+\sqrt d L_4+d a Z .
\]
则 \(\langle L_3^2\rangle=2ab yz,\ \langle L_4^2\rangle=2abY'Z,\ \langle L_3L_4\rangle=ab(yZ+Y'z-u)\)。

[程序的 triple()](../src/v9ds.py) 按 \((0,0,0,0,0,0,0,1,1,1)\) 给原始 303 块 CDR 迹计幂，合并 61 组最低阶不高于 \(-2\) 的非零分母组，得到
\[
 R_D=d^{-3}\frac{N_0+dN_1+O(d^2)}{D_0+O(d)}+O(d^{-1}).
\]
这里暂把 \(s_{13},s_{14}\) 视作独立变量，通分后 \(N_0,N_1,D_0\) 各 4505、16013、864 项。把这两条边换成共线值时，\(N_0\) 和对两条边的梯度均严格为零。故 \(d^{-3},d^{-5/2}\) 逐点消失。取 \(\partial_i=\partial/\partial s_{1i}\) 得
\[
 [d^2\langle R_D\rangle]_0=
 \left.
 \frac{N_1+ab\left(yz\partial_3^2+Y'Z\partial_4^2+
 (yZ+Y'z-u)\partial_3\partial_4\right)N_0}{D_0}
 \right|_{s_{13}=by,\ s_{14}=bY'} .
\]
以 \(C=1+y+Y'\)，\(\mathcal S_{34}\) 为 3、4 标签半和，直接与源天线比较得到
\[
 \boxed{
 [d^2\langle R_D\rangle]_0=
 \frac{C^2(1+b^2)+2a[a+(1+b)C]}{8b C^2}
 \;\mathcal S_{34}\,[d^2(E40i(1)+E40i(2))]_0 .}
 \tag{6}
\]
投影约分后有 1316 项分子、150 项分母。交叉乘法残差恒为零，同时程序要求不取 \(\mathcal S_{34}\) 时残差非零。由此检出少加一次序的错误。前因子正是 \(T(a,bC,C)/8\)。两套三体映射在此极限保持硬夸克，胶子输出为 \(Cp_5\)。例如 \(E_G\) 的两个中间系数趋于 1，\(E_A\) 的两个中间系数趋于 0，代入 DAK2 即得。并腿后测量相同。

### 6.3 首次映射后的两组

在 \(G30\) 组，DAK(5,4,3) 的两输出 \(g,s\) 在簇极限有固定正的母动量分数 \(v,1-v\)。这里先排除任一输出再软的退化比值。\(s_{gs}=d(u+z+Z)\)，\(G30\) 的首项与共同转角无关。\(g,s\) 的相对横向动量是原来两条的线性组合，故共同旋转正是其自旋投影。[mapped()](../src/v9ds.py) 独立对源 A40 作二阶法向展开。取 \(B=s_{1g}+s_{1s}\)、\(C'=s_{2g}+s_{2s}\)，以 \(s_{1g}/B=v\) 固定，\(s_{2g}/C'=v+\sqrt{s_{gs}}\,w\)，则 \(\langle w^2\rangle=2av(1-v)/(BC')\)。得到
\[
 [s_{gs}\langle A40\rangle]_0
  =T(a,B,C')\left[\frac{2v}{1-v}+\frac{2(1-v)}{v}+2v(1-v)\right].
\]
方括号由 sd30y5map 的两种次序的首项之和给出。C、D 两个末映射分别消去共线的一条，故两个迭代项正好抵消以上留数。这里无论哪条硬线作为反射序，取的分数在共线面相同。

先消去 5 时，\(A30\sim1/d\)，约化 \(\sigma=s_{3K'}=O(d)\)，开关阈值为 \(O(\sqrt d)\)，所以自旋半和打开。v7ds 的 B40 留数和 E30 的迭代在同一测量下抵消。固定比值且 \(\sigma/d\) 有正下界时，剩余的 \(d^{-3/2}\) 是共同横向反转下的奇项。围绕整个 \(345\) 做四方位平均后只剩 \(O(d^{-1})\)。这一步对非退化的固定比值成立，因为映射系数在此由质量比及正根号组成，沿有符号 \(\sqrt d\) 可 Taylor 展开。若有所有不变量的锐切，四个像仍需各自施加条件，不能无条件把此点值渐近用于边界。

## 7. 复核与剩余交叠

[独立探针](../src/v9ds_check.py) 用原始 REAL*16 核，保留实际两级映射与测量。所有像均验证最小边为 34。数据见 [全核记录](../results/v9ds_check.json)，输入 \(c=.02,\rho=.002\)。前一轴取 \(h=Y=10^{-7}\)。表中值均为 \(hbc\lambda^3{\cal K}\)。

|射线|单点|四个 34 方位|另配 \(\pm\mathbf n\)|
|---|---:|---:|---:|
|\(t=8,U=.19\)|−268.94|209.55|0.44449|
|\(t=.025,U=.19\)|1.7832|0.73489|0.41485|
|\(d_4\) 与真实相对斜率同阶|1.6247|0.2874|−0.075494|
|\(x=5hU\)|387.75|390.58|−1.1541|
|\(U=.004\)|−18951|189.02|0.44291|
|\(1-U=h\)|\(6.71\,10^5\)|\(6.71\,10^5\)|\(6.89\,10^4\)|

最后一行是特意对准 \(\mathbf w\) 移动中心的测试。即使做完两种平均也不能对每一条射线声称 \(O(1/h)\) 的核界。该区域要积的 \(d^2\mathbf R\) 面积为 \(O(h)\)。

另一轴取 \(h=10^{-6}, b=hc,\ U=10^{-8}\)。以胶子方向为中心取 \(\mathbf R=\sqrt h(\mathbf n+\sqrt U\,\mathbf m)\)，\(\mathbf m\) 为横向单位矢量，内部分离向量为 \(\sqrt{hUxy}\,\mathbf e\)。此处探针的 \(h\) 是 \(b/c\)，真实总方向的比值 \(1/Y\) 与它相差相对 \(O(\sqrt U)\)。在固定 \(\mathbf m\) 时取四个 \(\mathbf e\) 方向给 \(hU^2bc\lambda^3{\cal K}=6.8974\,10^{-4}\)。再把两条横向矢量绕胶子方向共同旋转四次，得到 \(hUbc\lambda^3{\cal K}=-1.4781770\)。把 \(U\) 改成 \(10^{-6}\)，后一量为 \(-1.4781817\)。这两个幂次的差异是实际自旋极点，不宜按统计噪声处理。

~~~bash
export PYTHONPATH="$PWD/build/lib:$PWD/src" OPENBLAS_NUM_THREADS=1
python src/v9ds.py
python src/v9ds_check.py
V9DS_FULL=1 python tests/v9ds_test.py -v
~~~

全核编译沿用 v5ad4 配置，普通测试重算有理恒等式并检查保存数据。对另一轴尚需控制 \(\tau/h\ll1,\tau/h\gg1\) 两个锥、\(\tau/h\sim1\) 内部当 \(s_{34}/s_{345}\) 与 \(\sigma/s_{345}\) 非固定时的联合界。式 (6) 只消去固定比值的 345 极点。特别是把 \(\sigma/d\) 的正下界去掉时，第二个 DAK 之前的实际共线中心不能按单条方向的 Taylor 处理。

## 8. 对准 234 移动极点的闭式积分验证

第 7 节的最后一行在配对后仍很大。这里把相应内层解析积掉，独立检验第 3 节为何必须保留两个不同的圆心。固定 \(c,b,\lambda\) 的非零值，远离其它映射极点，\(h\to0\)，取
\[
 \mathbf R=\sqrt{\tau h}\,d\,\mathbf a,\qquad U=1-\tau h d^2,
 \qquad \mathbf a\cdot\mathbf n=\cos\varphi .
\]
\(d\) 是半径，与第 6 节的缩放参数无关。固定 \(x,y\) 与内部方位，满足 (1) 且远离其边界。定义
\[
 A=1+\lambda,\qquad B=cA,\quad S_*=A+B+b,\quad P_x=x^2+y^2,
\]
\[
 C_* =\frac{b S_*^2 P_x}{4A}\,
 \mathscr L(A,B,b,\lambda/A)\, W_3(A,B,b).
\]
\(\mathscr L\) 是 [v6ds 第 1 节](v6ds.md) 给出的 \(q s_{gs} A40\) 对 \(\xi\) 的导数，三体测量按总质量平方 \(S_*\) 归一化。则在固定 \(d\ne1\) 有
\[
 \begin{aligned}
 \lim_{h\to0} h^2 K &=
 C_*\frac{1-d\cos\varphi}{1-2d\cos\varphi+d^2},\\
 \lim_{h\to0}\int\frac{d\varphi}{2\pi}\ h^2 K
 &= C_*\mathbf 1_{d<1}.
 \end{aligned}
 \tag{7}
\]
推导时用 \(\mathbf g_\perp=\lambda R_g(1+\rho h)\mathbf n+O(h^{3/2})\)，故
\(\mathbf s_\perp=\lambda h\sqrt\tau(d\mathbf a-\mathbf n)+O(h^{3/2})\)。记 \(s_{1s}=p,s_{2g}=C,s_{1g}=E,q=s_{2s}\)，则
\[
 q=\lambda h^2\tau|d\mathbf a-\mathbf n|^2+O(h^{5/2}),\qquad
 \xi=p-\frac{s_{gs}}{C+s_{gs}}(1+p)
 =\frac{2\mathbf g_\perp\cdot\mathbf s_\perp-E q}{C+s_{gs}}
 =\frac{2\lambda\tau h}{A}(d\cos\varphi-1)+O(h^{3/2}) .
\]
这里保留了未测量的 1、2 原始硬线。按 v6ds 的留数展开，唯一保留的线性项是
\(-S_*^2 P_x\mathscr L\xi W_3/(8\lambda^2 h q s_{gs})\) 在 \({\cal K}\) 中的贡献。两种 34 次序在此阶相同，\(S_*^2\) 把两个一次反幂的天线换回单位质量。另有 \(s_{gs}\to c\lambda\)。RR 和 \(E_G(2)\) 已由真实三共线留数抵消。乘 \(h^2bc\lambda^3\) 即得首行。固定 \(d\ne1\) 时误差对方位一致。首行的角函数是 \(1/(1-d e^{i\varphi})\) 的实部，积分直接给第二行。临界圆本身不用于交换极限，在其邻域用第 3 节的二维一次反幂界。面积 \(d^2\mathbf R/\pi=\tau h\,d(d^2)d\varphi/(2\pi)\) 补回一幂 \(h\)，所以这一层不会推翻尾界。

[实核复核](../results/v9ds_check.json) 取 \(t=8,x=.37,c=.02,\rho=.002\)，预测 \(C_*=-0.48541751698\) 左右。\(h=10^{-8}\) 时以 64 个中点做方位平均，\(d=0,.4,.75\) 均约为 \(-0.48541568\)，\(d=1.25,2,5\) 的绝对值均小于 \(2.2\,10^{-6}\)。这组数直接来自原来的全核，闭式不曾参与取样。可用 python tests/v9ds_test.py -v 复核中心值与第一个方位像。
