# 从独立矢量流母振幅核验三圈喷注函数的两粒子切口

[Gehrmann、Jakubčík、Mella、Syrrakos 与 Tancredi 的矢量流三体振幅](https://arxiv.org/abs/2306.10170)给出一条独立验证路线。直接展开他们的六份螺旋度系数，在任意胶子份额 \(0<y<1\) 下得到 [Guan 等](https://arxiv.org/abs/2408.03019) 的一圈时间样劈裂振幅到 \(\epsilon^3\)（实部、虚部）及二圈振幅实部到 \(\epsilon^1\)。全部颜色逐项相等。按胶子份额重新积分后，二圈与树的干涉、一圈模方在 \(\epsilon^{-4},\ldots,\epsilon^1\) 的系数分别与 [项目两粒子表](../results/v20end_pair.json) 完全相等。

另从 [Duhr、Gehrmann 与 Jaquier（DGJ）](https://arxiv.org/abs/1411.3587) 的 CDR 结果出发，其附录 A 印式与上述两套振幅有差异，最早出现于 \(\epsilon^{-3}\)。下文给出完整的差函数。独立母振幅支持项目所用的系数。此次核验没有改变 [端点结果](v20closed.md)。它只覆盖 \(K_{3q;2}\)，不检验 \(K_{3q;3},K_{3q;4}\) 的相空间积分。

## 1. 用母振幅的对数项隔离劈裂振幅

取 \(Q^2=1,\ \mu^2=Q^2,\ d=4-2\epsilon\)，记 \(y=s_{13}/Q^2,\ z=s_{23}/Q^2\)。这里 \(z\) 是趋于零的三体不变量，与 EEC 的角度变量分开。令腿 2、3 共线，胶子 3 的极限份额为 \(y\)，同支夸克或反夸克的份额为 \(x=1-y\)。下式均去掉电流耦合、生成元和树振幅。

在 [2306.10170 式 (6.33)–(6.36)](https://arxiv.org/pdf/2306.10170#page=18) 中只保留非 singlet 矢量流。用横向轻子流选取两个独立分量。对 \(\alpha\) 支取 \(\langle5|\propto\langle1|\)、\(|6]\propto Q|1\rangle\)，此时 \(\langle516]=0,\ \langle536]=-\langle526]\)。对 \(\gamma\) 支取 \(|6]\propto|2]\)、\(\langle5|\propto[2|Q\)，此时 \(\langle526]=0,\ \langle536]=-\langle516]\)。两支与各自树振幅的比分别为
\[
 A_\alpha=-\frac{yz}{4}\,[\alpha_3+y(\alpha_1-\alpha_2)],\qquad
 A_\gamma=-\frac{yz}{4}\,[\gamma_3+z(\gamma_2-\gamma_1)].
\]
树级两式均为 1。取 \([z^0]\) 时把 \(\log z\) 保留为形式变量。以下分别对 \(A_\gamma,A_\alpha\) 使用 \(S_+,S_-\)，即 Guan 数据中的第 0、1 列。

母振幅以 \(a=\alpha_s/(2\pi)\) 展开。\(S_i\) 表示用 \(\alpha_s/\pi\) 展开的裸劈裂振幅系数，保留时间样相位并去掉 \(z^{-i\epsilon}\)。把 \(S_\epsilon=(4\pi)^\epsilon e^{-\gamma_E\epsilon}\) 吸收到裸耦合。用 \(F_i\) 表示按 \(a\) 展开的裸夸克形状因子。由振幅共线因子化及 [2306.10170 式 (5.1)–(5.3)](https://arxiv.org/pdf/2306.10170#page=10) 的耦合重整化，有
\[
\begin{aligned}
 \bar A_1&=F_1+2z^{-\epsilon}S_1,\\
 \bar A_2&=F_2+2F_1 z^{-\epsilon}S_1+4z^{-2\epsilon}S_2,\\
 A_1^R&=\bar A_1-\frac{\beta_0}{2\epsilon},\\
 A_2^R&=\bar A_2-\frac{3\beta_0}{2\epsilon}\bar A_1
   +\frac{3\beta_0^2}{8\epsilon^2}-\frac{\beta_1}{4\epsilon}.
\end{aligned}
\]
这里 \(\beta_0=(11N-2n_f)/6,\ \beta_1=(17N^2-5N n_f-3C_F n_f)/6,\ N=C_A,\ C_F=(N^2-1)/(2N)\)。特别地，
\[
\begin{aligned}
 [\epsilon^{p+1}\log z]A_1^R&=-2[\epsilon^p]S_1,\\
 [\epsilon^{p+1}\log z]A_2^R&=-[\epsilon^p]\left(8S_2+2F_1 S_1-\frac{3\beta_0}{\epsilon}S_1\right).
\end{aligned}
\]
二圈形状因子完全消失。一圈项由无质量三角形给出
\[
 c_\Gamma=e^{\gamma_E\epsilon}
 \frac{\Gamma^2(1-\epsilon)\Gamma(1+\epsilon)}{\Gamma(1-2\epsilon)},\qquad
 F_1=-C_F e^{i\pi\epsilon} c_\Gamma
 \frac{2-\epsilon+2\epsilon^2}{2\epsilon^2(1-2\epsilon)}.
\]
因此可先用母振幅一圈项求 \(S_1\)，再用二圈项求 \(S_2\)。[程序](../src/v20k3ind_vector.py)将这两个三角关系写成逐项差，检验一圈的复数系数、二圈对干涉有贡献的实系数。在检验最后一阶时，母振幅分别用到 \(\epsilon^4,\epsilon^2\)。二圈 \([\epsilon^2\log z]\) 在两种螺旋度上有 265、267 个非零的颜色、超越常数和 GPL 字组合。每项的有理函数差均为零。

还有一个无须一圈形状因子的检查。对已剥去外部生成元的系数多项式代入 \(N=1,n_f=0\)，即形式投影 \(C_F=0,C_A=1\)。在这个投影下 \(F_1=F_2=0\)，可直接用 \([\log^0 z]\) 检验上面两个重整化关系。两种螺旋度的 \([\epsilon^1\log^0 z] A_2^R\) 各有 88 个非零组合，均通过。投影只针对颜色多项式。

## 2. 精确实现

[作者附件](https://users.hepforge.org/~petr-jak/Vjet_2L.html)使用 \(G_w(y)\) 和 \(G_v(z)\)。前者的字母为 0、1，后者另有 \(-y,1-y\)。在 \(z\to0\) 留主幂时，\(\alpha_i,\gamma_3\) 的有理分母至多有二阶极，\(\gamma_1,\gamma_2\) 至多有三阶极。上节投影分别乘 \(z\) 或 \(z^2\)，故只需各正则因子到 \(z^1\)。程序在每个表达式节点求分母极阶上界，乘法相加，加法取大，用最高极阶和下一阶构造结果。

取 \(G\) 的核为 \(dt/(t-c)\)。全零字为 \(\log^m z/m!\)，至少含两个非零字母的字从 \(z^2\) 开始。对仅有单个非零字母的字，可由逐层积分得到
\[
 [z\log^j z]G_{0^u c 0^v}(z)
   = \frac{(-1)^{v-j+1}}{c\,j!}\binom{u+v-j}{v-j},
 \qquad c\ne0,\quad 0\le j\le v.
\]
只保留 \(j=0,1\)。Guan 数据对应 \(x=1-y\) 的字，通过折线恒等式
\[
 G_{a_1\ldots a_m}(1-y)
 =\sum_{i=0}^{m} G_{1-a_1,\ldots,1-a_i}(y)\,
  \operatorname{Reg}G_{a_{i+1},\ldots,a_m}(1)
\]
换基。通过 shuffle 处理端点正则值和乘积。只需权五以内的二元字。保留 \(N\) 的 Laurent 幂及 \(n_f\) 的幂，按字及常数组合分组，通分后以有理多项式逐项比较。检查同时排除了投影后残留的伪极。未对份额变量采样或用数值拟合常数。

## 3. CDR 迹和独立积分

对无质量夸克劈裂，横向仅有一条独立单位矢量 \(\hat k\)。守手征的横向矢量矩阵可分解为 \(\hat k^i\) 和 \(\gamma_\perp^{[i}\gamma_\perp^{j]}\hat k_j\)。更高反对称秩需要更多独立横向矢量。两项在自旋平均后正交，平方范数之比是 \(1:(1-2\epsilon)\)。取它们的系数为 \((u_1+u_2)/2,(u_1-u_2)/2\)，其中 \(u=(S_+,x S_-)\)。于是按树级 AP 核归一的双线性型为
\[
 B(u,v)=u_1v_1^*+u_2v_2^*-\epsilon(u_1-u_2)(v_1-v_2)^* .
\]
下文用 \(u^{(l)}\) 表示第 \(l\) 圈向量，\(u^{(0)}=(1,x)\)。树级 \(B(u^{(0)},u^{(0)})=1+x^2-\epsilon y^2\)，与 \(y P_{gq}^{(0)}/C_F\) 相同。

在 \(h=\alpha_s/(4\pi)\) 约定下，两粒子切口是
\[
 K_{3q;2}=64 C_F \frac{e^{\gamma_E\epsilon}}{\Gamma(1-\epsilon)}
 \int_0^1dy\, x(xy)^{-4\epsilon}\left[2\Re B(u^{(2)},u^{(0)})+B(u^{(1)},u^{(1)})\right].
\]
\(64=4^3\) 来自 \(\alpha_s/\pi=4h\)。两体测量和树核给出 \(x\)，两体横动量相空间给出 \((xy)^{-2\epsilon}\)，两圈劈裂再给 \((xy)^{-2\epsilon}\)。

[独立积分器](../src/v20k3ind_pair.py)采用胶子份额 \(y\)。先将已通过上节恒等式的系数换至 \(G_w(y)\)，再乘相空间展开。令 \(I_n(w)=\int_0^1 y^{n-1}G_w(y)dy,\ n>0\)，则
\[
 I_n(\varnothing)=\frac1n,\quad
 I_n(0w)=\frac{\operatorname{Reg}G_{0w}(1)-I_n(w)}{n},\quad
 I_n(1w)=-\frac1n\sum_{k=1}^n I_k(w).
\]
最后一式取 \((y^n-1)/n\) 为原函数。积分器没有调用原两体程序。分别计算两项再对照 [v20end_pair.json](../results/v20end_pair.json) 的每个颜色、每个 Laurent 系数。

## 4. DGJ 印式的可检查差异

把 [DGJ 附录 A](https://link.springer.com/content/pdf/10.1007/JHEP02%282015%29077.pdf#page=14) 的式 (A.1) 及所列 \(U_{gq},V_{gq}\) 之和记为 \(D(y,\epsilon)\)，其中变量为**胶子**份额 \(y\)，按式 (3.10) 包含各项的 \(y^{-k\epsilon}\)。这里直接比较附录的括号内容。本次比较将每圈的 \(c_\Gamma/2\) 与时间样相位作为单独的环因子，转回 \(a\) 展开的实振幅系数时乘 \((c_\Gamma/2)^2\cos(2\pi\epsilon)\)，其中 \(1/4\) 与领极 \(P^{(0)}N^2/(8\epsilon^4)\) 一致。记
\[
 D_{\rm amp}=\frac{16C_F}{y c_\Gamma^2\cos(2\pi\epsilon)}
 \Re B(u^{(2)},u^{(0)}),\qquad
 P^{(0)}=C_F\left(\frac{1+(1-y)^2}{y}-\epsilon y\right).
\]
[符号核验](../src/v20k3ind_cdr.py)得到
\[
\begin{aligned}
 D_{\rm amp}-D
 &= -\frac{3N\beta_0}{4\epsilon^3}\,
       y^{-2\epsilon}(1-y)^{2\epsilon}P^{(0)}
 +\frac{(N-2C_F)\beta_0}{\epsilon^2}\, H_1P^{(0)}
 \\ &\quad
 -\frac{2N^2}{\epsilon^2}\,y^{-\epsilon}(3H_{1,1}+H_2)P^{(0)}
 +3\epsilon C_FN^2\zeta_3+O(\epsilon^2),
\end{aligned}
\]
其中 \(H_1=-\ln(1-y),\ H_{1,1}=H_1^2/2,\ H_2=\operatorname{Li}_2(y)\)。这是一种方便复核的差函数分解，不能据此认定原文的具体排印过程或原作者内部计算采用了何种表达式。脚本直接解析公开 TeX，唯一恢复的括号位于 \(V_{gq}^{(2,2)}\) 换页处 \(N\) 色块末端。原有三个相关印式在期刊版的 (A.1)、(A.6)、(A.15) 亦可对照。

两边乘 \(y c_\Gamma^2\cos(2\pi\epsilon)\)，按 \((\epsilon\text{ 次数},G\text{ 字})\) 展开。原差在 \(\epsilon^{-3},\ldots,\epsilon^1\) 分别有 1、5、12、24、45 项，扣去右端后全部 120 个组合为零。前三项差异已影响负幂。最后一项最易被只检查极点的方法忽略，它在 \(K_{3q;2}\) 的 \(\epsilon^1\) 系数贡献
\[
 8\int_0^1 y(1-y)\,3C_FN^2\zeta_3\,dy=4C_FN^2\zeta_3.
\]
单独这一差异对应 \(J_{3q}\) 的 \(-4C_FN^2\zeta_3/3\) 和 \(V_0\) 的 \(-C_FN^2\zeta_3/12\)。这些数说明差异的灵敏度。项目已采用母振幅支持的取值，不需要再加修正。

## 复现

在项目根目录配置 `PYTHONPATH` 包含 `build/lib` 和 `src`，运行

~~~powershell
python tests/v20k3ind.py
~~~

[取数脚本](../src/v20k3ind_source.py)检查 [HepForge](https://users.hepforge.org/~petr-jak/Vjet_2L.html) 六份原始 `.m` 及 [DGJ 源包](https://arxiv.org/src/1411.3587) 的 SHA-256。缺失的缓存会从这两个公开来源补取到 `build/v20k3ind_*`。只读取公式，不运行外部代码。[回归程序](../tests/v20k3ind.py)默认复算并对照[归档](../results/v20k3ind.json)，附加 `--archive` 则重新生成该归档。
