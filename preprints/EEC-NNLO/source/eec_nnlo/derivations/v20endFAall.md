# 四粒子夸克切口中第 60 至 63 组的三色装配

输入为 [共线记录](../results/v20jet4_rows.jsonl.gz) 中同时含 \(Q_{012}, Q_{023}, Q_{0123}\) 的行。这里的 \(K_{3q;4}\) 采用 \((\alpha_s/(4\pi))^3\) 归一化，\(b=-\epsilon\)。各表含展开到一次的 \(b,\epsilon\) 两套系数，并按原始分组列出进入每条计算路径的记录数。以下只涉及无 \(n_f\) 的三个颜色。含 \(n_f\) 的 \(C_F C_A T_F n_f\) 已在 [FAf](v20endface_FAf.md) 中另行装配。

|颜色及结果|无 \(03,23\) 角极点|直接谐和积分|第 61 组角极点|第 60 组 \(m_3=-1\) 角极点|总数|
|---|---:|---:|---:|---:|---:|
|[\(C_F^3\)](../results/v20endFAall_0.json)|2566|2954|608|378|6506|
|[\(C_F^2 C_A\)](../results/v20endFAall_1.json)|3416|4140|948|720|9224|
|[\(C_F C_A^2\)](../results/v20endFAall_2.json)|5326|5068|1050|942|12386|

## 分组及还原

[装配入口](../src/v20endFAcollect.py) 用 \(m_3=X_3-d_{03}-d_{13}-d_{23}\) 划分第 60 组，并先检查每一组的三个计数 \(\texttt{without_T}+\texttt{with_T}+\texttt{gram}=\texttt{total}\)。第 61 组的 \(\texttt{with_T}\) 走单独的分部积分。上表四栏没有交集，共 28116 行。

第 60 至 63 组本身的首两阶为
\[
\begin{array}{c|cc}
 & [b^{-4}]&[b^{-3}]\\\hline
 C_F^3&0&-260/9+8\pi^2/3\\
 C_F^2C_A&2&256/9-14\pi^2/3\\
 C_FC_A^2&7/3&-497/9+2\pi^2
\end{array}
\]
逐色加入其它四体树和三体一圈切口后，[第一色](../results/v20jetjoin_FFF.json)、[第二色](../results/v20jetjoin_FFA.json)、[第三色](../results/v20jetjoin_FAA.json) 均通过全部检查，\(b^{-5}\) 至 \(b^0\) 的目标差值为零。一次项进入 [Mellin 接触公式](v20endface.md)，给出 \(V_0\) 及 \(J_{3q}\)。另有一项独立的 [\(\mathcal N=4\) 权六对照](v20endFAweight.md)。

- \(\texttt{plain}\) 包含 [无极点积分](v20endFAcore.md) 及第 60、62、63 组的约掉角极点的多项式项。第 61 组已经在 [J7 归约](v20endFAJ7.md) 中处理整个角分子。
- \(\texttt{J7_lower}\) 是第 61 组经归约后留在谐和积分之外的部分，已除以 \(4+7b\)。同一归约产生的第 762 表仍需谐和积分，在下一个分量中加入。
- \(\texttt{pole_0},\ldots,\texttt{pole_3}\) 是 [谐和参数](v20endFApole.md) 的四种方向，依次为角极点 \(03,23\) 及再含 \(12\) 极点的两种情形。第 763 表把第 762 表与乘过 \(4+7b\) 的直接谐和分子相加，积分后统一除以 \(4+7b\)。已单独积分的 \(C_F^3\) 第 60 组四个方向及第 62 组后两个方向均从第 763 表排除，最后按原权重加入。第四个方向的全部原始有理系数逐项满足颜色比例 \(1:-3/2:1/2\)。
- \(\texttt{S_pole}\) 由 [Gram 主积分及余项](v20endFAS.md)、[低拓扑](v20jetdbl_gram.md) 和 [标量一次项](v20endFAstar.md) 还原。
- \(\texttt{r_face_log},\texttt{r_face_W}\) 是 [联合端点的两种补偿](v20endFAres.md)。后者只含第 60 至 63 组及其子图。第 56 至 59 组原生 \(I=(7,13)\) 的同类补偿属于 [全树总和](../src/v20jetjoin.py) 的 \(\texttt{endFAmixW_native}\)，不能再加入本表。

## 复算

在项目目录使用已有的低拓扑表、标量表和角分子表时，[复算入口](../src/v20endFArebuild.py) 的 \(\texttt{assemble}\) 只重新合并精确式。删除参数 \(\texttt{assemble}\) 会按需重建缺失的无极点、谐和及端点扇区。程序优先读取已经完整的扇区结果。若要从上游输入重新生成全部大表，宜在单独的工作副本中运行，保留已有数据以便比较。

~~~powershell
$env:PYTHONPATH="$PWD\build\lib;$PWD\src"
$env:OPENBLAS_NUM_THREADS=1
python src/v20endFArebuild.py assemble
python tests/v20endFAfinal.py --joined
~~~

第二条命令要求已存在三个颜色的完整全树表。它检查原始记录划分、第四方向的联合端点比例、两个 Gram 接触项的归属、全树零斜率项只计一次、未调节留数为零、RG 目标及 \(V_0,J_{3q}\) 的转换。单独核对第 60 至 63 组时省略 \(\texttt{--joined}\)。

重建本组中间表时，以下顺序以已备好的第 60 组 FAf 角 Gram 记录、[两项边界主积分](v20endFAJ7.md)、[标量边界](v20endFAstar.md) 为前提。生成 \(\texttt{v20endFAS_rows}\) 后按 [低拓扑复现命令](v20jetdbl_gram.md) 生成 \(\texttt{v20jetdbl_gram_low.json}\)。若 FAf 的第 760 表尚未生成，先运行 \(\texttt{python src/v20endFAover.py}\)。

~~~powershell
python src/v20endFASred.py 0 1 2 4
python src/v20endFAShigh.py 0 2 1
python src/v20endFAJ7red.py 0 1 2
python src/v20endFAJ7core.py
python src/v20endFAJ7tree.py
python src/v20endFAJ7safe.py
python src/v20endFAJ7contact.py
python src/v20endFAJ7mix.py
python src/v20endFAstar.py
python src/v20endFArebuild.py
~~~

三条较小的独立复算分别为

~~~powershell
python tests/v20endFAJ7bubble.py
python tests/v20endFAresbeta.py
python tests/v20endFAresmatch.py 0 1 2
~~~

第一条仅用两个角分量复算 \(D^b/E\) 项。第二条通过两个 Euler Beta 函数复算降阶后的联合端点。第三条将 \(Q_{023}/Q_{023}\) 插入 \(I=(7,15)\) 的谱系，比较两种积分次序的结果。
