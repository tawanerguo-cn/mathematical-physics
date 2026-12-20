# 五体全连通组的普通区系数

对 [固定 \(x\) 角核](v20mellin.md) 去掉 \(G_3\)、\(x\) 的显式权和 \((1+x)^{-J}\)，保留完整 CDR 源微分。以下结果针对 [剩余的 497 个全连通 RR 分母组](v20ledger.md)，用 \(b=-\epsilon\)。记 \(Q^{\mathrm{ord}}_n(b)\) 为固定正参数展开的 \(x^n\) 系数。**对每个 \(n\ge0\)，这 497 组在普通区均可用有理运算和多重 ζ 值逐阶积分。** 路径仅由掩码决定。下表的记录数指分母组中的全部原始分子行，包含因 \(m_{01}>n\) 在低阶消失的行。

|做法|组数|原始行数|证据|
|---|---:|---:|---|
|含独立掩码 3，普通区无尺度|132|257849|下述 \(v_3\) 缩放|
|合并仅含一条旁观腿的参数，逐射线积分|342|645195|[逐组消元次序](../results/v20rhard_scan.json)|
|对相同旁观对的参数做差商|23|62293|[118 个分支的消元次序](../results/v20rhard_fold.json)|
|合计|497|965337|[路径与分子核验](../results/v20rhard_check.json)|

这些计数覆盖所有组的**解析路径**。本页保留 7 个完整分母组的逐组样本，另有其中两组的 \(n=1\) 和一组的 \(n=2\)。后续已将 \(n=0\) 收缩到 \(b^0\)，并扩展到所有不含掩码 3 的 464 组，见 [逐色总和与核验](v20rhard_total.md)。非普通区的移动幂、区域合并、对 \(n\) 求和与物理角度上的反演不在本页结论内。

## 1　一个保留全部源的齐次变换

沿用 [原有源角核](v20analytic.md) 的定义，取 \(h=1+b,\ \eta=3+2b\)。三条旁观腿 \(i=2,3,4\) 的正坐标为 \(r_i\)，固定其中一条为 1，记 \(R=\sum_i r_i\)，其余两条为 \(r_p,r_q\)。设
\[
 A=1+\sum_i r_i w_{0i},\qquad B=1+\sum_i r_i w_{1i},\qquad
 M=1+\operatorname{diag}(Lr)-L\operatorname{diag}r,\quad D=\det M ,
\]
其中 \(L_{ij}=w_{ij}\) 在旁观腿之间取值，对角为零。于是 \(T=DAB\)。对分子行 \((\lambda b^j,m)\) 和分母重数 \(d_I\)，固定参数的展开给出
\[
 \frac{\lambda b^j(-1)^n(\eta)_n}{n!\prod_I\Gamma(d_I)}
 \int (r_pr_q)^h R^{-1-3b}
 \prod_I v_I^{d_I}\,
 \left.(-\partial_\sigma)^m
 \left[D^{-h-n}(AB)^{-\eta-n}V^n\right]\right|_{\sigma=0}
 d\log r_p\,d\log r_q\prod_I d\log v_I. \tag{1}
\]
\((\eta)_n\) 是上升阶乘。若有掩码 3，只有 \(w_{01}\) 含 \(v_3\)，故 (1) 关于 \(v_3\) 仅剩无尺度幂。采用解析延拓把这些普通区项置零。这一组的全核仍可有贡献，例如先精确积分 \(v_3\) 会生成 \(x^{-d_3}\)，其后续展开也可能含非负整数次幂。其余各组若 \(m_{01}>n\)，整行直接为零。

令 \(t_I=R v_I,\ \xi_{ij}=R\sigma_{ij}\)，写
\[
 W_{ij}=\xi_{ij}+\sum_{I\supset\{i,j\}}t_I,\quad
 U_{ij}=1+W_{ij},\quad \mathcal M=RM,\qquad W_{ii}=0 .
\]
直接展开三阶行列式，得到
\[
 \begin{aligned}
 \bar A&=RA=\sum_i r_i U_{0i},&
 \bar B&=RB=\sum_i r_i U_{1i},\\
 \bar D&=RD=\sum_i r_i\prod_{j\ne i,\ j\ge2}U_{ij},&
 \det\mathcal M&=R^2\bar D,\\
 \bar V&=R^3 V
 =\det\begin{pmatrix}
 \mathcal M &(W_{0i})\\
 -(r_jW_{1j})&W_{01}
 \end{pmatrix}.
 \end{aligned} \tag{2}
\]
关键是 \(\bar D,\bar A,\bar B\) 对两条旁观能量都线性。所有原始行满足 \(|m|=\sum_I d_I-2\)。源导数带来 \(R^{|m|}\)，质量参数带来 \(R^{-\sum d_I}\)，与其余幂合并给出 \(R^{4+2b}\)，不依赖 \(n\)。把 (1) 的被积函数改写为
\[
 (r_pr_q)^h R^{4+2b}\prod_I t_I^{d_I}\,
 \left.(-\partial_\xi)^m
 [\bar D^{-h-n}(\bar A\bar B)^{-\eta-n}\bar V^n]\right|_{\xi=0}
 \,d\log r_p\,d\log r_q\prod_I d\log t_I . \tag{3}
\]
常数沿用 (1)。[分子实现](../src/v20rhard_eval.py) 用 \((-1)^{|m|}\prod_e m_e![\xi^m]\) 提取导数。为计算 \([\xi^u]\bar V^n\)，只需展开
\[
 \sum_{\ell=0}^{\min(n,|u|)}\binom n\ell
       \bar V_0^{n-\ell}[\xi^u]\,(\bar V-\bar V_0)^\ell .
\]
其余源分配给 \(\bar A,\bar B,\bar D\)。每个分母的底数均取零源值，任意高的 \(n\) 只改变多项式和整数指数。下文省略零源下标。

## 2　消去单旁观腿参数

完成分子展开后，每一项含
\(\bar A^{-\alpha}\bar B^{-\beta}\bar D^{-\delta}\)
与 \(\prod_I t_I^{k_I-1}dt_I\)，其中
\[
 \alpha=a+2b,\quad\beta=c+2b,\quad\delta=d+b,\quad
 k_I=d_I+\text{本项的 }t_I\text{ 次数}\ge1.
\]
\(a,c,d\) 均为正整数。若 \(I\) 只含旁观腿 \(i\)，以 \(s_I=r_i t_I\) 换元，提出 \(r_i^{-k_I}\)。只进入 \(\bar A\) 的这些参数给出
\[
 \int_{\mathbb R_+^{|S|}}(\bar A_*+\textstyle\sum_{I\in S}s_I)^{-\alpha}
  \prod_{I\in S}s_I^{k_I-1}\,ds_I
 =\bar A_*^{-\alpha+K}\frac{\Gamma(\alpha-K)}{\Gamma(\alpha)}
 \prod_{I\in S}\Gamma(k_I),\qquad K=\sum_{I\in S}k_I .
\]
只进入 \(\bar B\) 的参数同理。共同进入两个分母的 \(7,11,19\) 合成一个 \(q=\sum s_I\)，测度变为 \(q^{K-1}dq\,\prod\Gamma(k_I)/\Gamma(K)\)。

掩码 \(28,29,30\) 包含全部旁观腿。令 \(H=1+\sum_{I\ge28}t_I\)，再令每个双旁观腿的 \(t_I=H u_I\)，以及 \(q=H u_0\)。各自提出 \(H^{k_I}\) 和 \(H^K\)。此时 \(\bar D\) 整体含 \(H^2\)，除去该因子后只含双旁观腿质量。完整的 \(\bar A,\bar B,\bar D,R,H\) 保留在 [路径生成器](../src/v20rhard.py) 内，所有幂随因式分解自动合并。

## 3　余下 23 组的逆 Laplace 变换

这 23 组都含两簇双旁观腿的质量参数。每簇 \(C\) 固定同一对旁观腿 \(i,j\)，记 \(E_C=r_i+r_j\)。在各簇内只改变掩码中是否包含探测腿 0 或 1。先用正参数 \(s,t\) 表示两个探测分母，
\[
 \frac1{\bar A^\alpha \bar B^\beta}
 =\int_0^\infty\!\!\int_0^\infty
 \frac{s^{\alpha-1}t^{\beta-1}e^{-s\bar A-t\bar B}}
 {\Gamma(\alpha)\Gamma(\beta)}\,ds\,dt .
\]
先做这步时，前节消去的单旁观腿参数也可直接给出 \(s^{-k_I},t^{-k_I},(s+t)^{-k_I}\) 之一，并带有 \(\Gamma(k_I)r_i^{-k_I}\)。

在一个簇中取结点 \(\ell_I=\mathbf 1_{0\in I}s+\mathbf 1_{1\in I}t\)。固定 \(z_C=\sum_{I\in C}t_I\) 时，\(\bar D\) 只依赖 \(z_C\)。取簇内卷积关于 \(z_C\) 的 Laplace 变换，得到
\[
 \prod_{I\in C}\frac{\Gamma(k_I)}{(p+E_C\ell_I)^{k_I}} .
\]
对每个选中结点 \(u\) 和每个 \(1\le l\le k_u\)，对 \(p=-E_C\ell_u\) 做部分分式，逆变换后的项是
\[
 \frac{z_C^{l-1}e^{-z_C E_C\ell_u}}{\Gamma(l)}
 \left(\prod_{I\in C}\Gamma(k_I)\right)
 \sum_{\substack{j_I\ge0\ (I\ne u)\\ \sum j_I=k_u-l}}
 \prod_{I\ne u}
 \frac{(-1)^{j_I}\binom{k_I+j_I-1}{j_I}}
 {[E_C(\ell_I-\ell_u)]^{k_I+j_I}} . \tag{4}
\]
在这些组的每一簇，\(s\) 与 \(t\) 从不同时作为结点。差只可能是 \(\pm s,\pm t,\pm(s+t)\)。即使簇中有 \(0\) 和 \(s+t\)，选中中间结点时也没有 \(s+t\) 分母。这个区分使 118 个分支都只需单位字母。

令 (4) 及单旁观腿积分产生的负次幂为 \(s^{-U}t^{-V}(s+t)^{-W}\)，写 \(\alpha'=\alpha-U,\ \beta'=\beta-V\)。把簇内质量全部替换为选中掩码的质量 \(z_C\)，得到 \(A',B'\)。若 \(W=0\)，余下探测参数给出
\[
 \frac{\Gamma(\alpha')\Gamma(\beta')}{\Gamma(\alpha)\Gamma(\beta)}
 (A')^{-\alpha'}(B')^{-\beta'} .
\]
若 \(W>0\)，取 \(w=t/s\) 后得到
\[
 \frac{\Gamma(\alpha'+\beta'-W)}{\Gamma(\alpha)\Gamma(\beta)}
 \int_0^\infty \frac{w^{\beta'-1}(1+w)^{-W}\,dw}
 {(A'+wB')^{\alpha'+\beta'-W}} . \tag{5}
\]
Gamma 比值去掉有理函数后仅剩 \(\Gamma(1+4b)/\Gamma(1+2b)^2\)。另一路径把 \((s+t)^{-W}\) 写成单个正参数 \(q\) 的 Laplace 积分，继而使用 \(A'+q,B'+q\) 及测度 \(q^{W-1}dq/\Gamma(W)\)。[两种实现](../src/v20rhard_knot.py) 均已给出。70 个分支直接分离，另 48 个分支在两种形式下均通过字母检查。普通区中的 \(\bar V^n\) 只使 (4) 出现更高的重结点阶数。

## 4　收敛域与字母的核验

令正变量沿射线 \(X_i=\tau^{v_i}\) 缩放，\(\tau\to0^+\)。用 \(\nu\) 记多项式的最低阶，令 \(m=\min_i\nu(r_i)\)，固定腿阶为零。由于各底数的系数非负，\(\nu(\bar A),\nu(\bar B),\nu(\bar D)\le m\)。分离形式的测度中 \(b\) 的系数沿射线为
\[
 \sum_i(\nu(r_i)-m)+2(m-\nu(\bar A))+2(m-\nu(\bar B))+(m-\nu(\bar D)).
\]
在 (5) 中，令 \(u=\nu(w)\)，上式中间两项改为
\[
 2|u|+4(m+\min(0,u)-\nu(A'+wB')) .
\]
每项均非负。总斜率为零要求所有旁观腿和 \(w\) 的阶为零，且各底数保持有限。剩余质量都进入某个底数，故只能向零缩小，此时 \(H\) 阶也为零。各质量在 \(d\log\) 测度中的幂均为正整数，尤其差商后的幂为 \(l\ge1\)。因此非零射线上零斜率时常数阶严格为正。对固定 \(n\)，有限个多项式的共同 Newton 扇给出有限个条件，足够大的实 \(b\) 同时保证绝对收敛，之后可亚纯延拓。含独立掩码 3 的组按第 1 节另行处理。

[消元检查](../tests/v20rhard_check.py) 对支持集逐层重放正射线次序。若当前变量为 \(u\)，保留不依赖 \(u\) 的因子，对每个 \(a u+c\) 加入 \(a,c\)，对两两根加入 \(a_i c_j-a_j c_i\) 的不可约因子。每一层都验证次数至多一、系数为正、后续变量按次序趋零时 \(c/a\) 的首个非零系数为 1。这样 [正射线联络](v20jetray.md) 的每层边界都只需要单位尺度的正则化积分，换到单位区间后字母为 \(0,1\)。342 个直接组共检查 3157 个首系数，118 个差商分支检查 912 个，辅助质量形式另外检查 402 个。路径与扭曲因子的 \(b\) 斜率对 \(n\) 不变，故相同字母结论适用于所有 \(n\)。

每个直接组的射线维数加单旁观腿积分的显式 Gamma 极点数至多 \(2+\#\{I\}\le8\)。差商形式至多六维，另有至多两个显式 Gamma 极点。因此到 \(b^0\) 所需的最高权不超过八，恰在现有正则化常数库内。该上界不限制整数幂的增长，实际高阶 \(n\) 的分子收缩量仍会增大。

## 5　已完成的值与复现

[样本表](../results/v20rhard_samples.json) 逐色给出组号 187、192、222、510、561、584、626 的完整 \(n=0\) 系数，并给出 187、626 的 \(n=1\)。[二阶样本](../results/v20rhard_n2.json) 给出 626 的 \(n=2\)。例如，187 的 \(F^3\) 项为
\[
 \begin{aligned}
 Q^{\rm ord}_0&=\frac{11}{40 b^2}
 +\frac{5\pi^2/4-10277/600}{b}
 +\frac{961423}{18000}+\frac{419\pi^2}{80}-90\zeta(3)+O(b),\\
 Q^{\rm ord}_1&=\frac{51}{40 b^2}
 +\frac{51/200-3\pi^2/4}{b}
 +\frac{45217}{2000}-\frac{701\pi^2}{80}+54\zeta(3)+O(b).
 \end{aligned}
\]
626 的 \(FA^2\) 二阶项为
\[
 Q^{\rm ord}_2=
 \frac{-4423563/80+11205\pi^2/2}{b}
 +\frac{195538569}{2240}+\frac{210267\pi^2}{4}
 -504225\zeta(3)+O(b).
\]
187、192、584、626 的六条样本以不同旁观腿为规范并保留全部单旁观腿质量，561 逐项比较直接积分与差商，510 的 \(F^3\) 在所有分支上比较 (5) 与辅助质量形式。八次对照均在有理数与多重 ζ 值基上精确相等。另对 99 个带重数的部分分式恒等式做有理点检验，并在 187、510、626 以原始未缩放的 [Family](../src/v20kernel.py) 的 \(D,K\) 展开逐次比较完整分子，626 检到 \(n=2\)。

在专题根目录单线程运行以下命令可重建路径、样本和验证表。

~~~powershell
$env:PYTHONPATH="$PWD\build\lib;$PWD\src"
$env:OPENBLAS_NUM_THREADS=1
$env:OMP_NUM_THREADS=1
python src/v20rhard_scan.py
python src/v20rhard_fold.py
python src/v20rhard_run.py
python src/v20rhard_run.py --n2
python tests/v20rhard_check.py
~~~

[逐组接口](../src/v20rhard_run.py) 用 `stream([187,510],ns=(0,),colors=(0,))` 按输入文件次序读取分母组并逐色返回。输出中 `b` 的键为 \(b\) 的幂次，值为精确表达式。默认读取指定组的所有颜色。索引和颜色均从零开始。只请求单个颜色时也会保留该颜色下所有分子行。
