# FAf 的 126 条交叠极点

这里取 \(b=-\epsilon\)。原表由 `v20endFAsplit.split60(4)[0]` 读入，两种附加极点各 63 条。结果均含喷注树的整体归一化。[126 条结果](../results/v20jetdbl_over.json) 与 [互补项](../results/v20endFAcore_sum.json) 相加后，FAf 第 60 至 63 组共 2694 条得到
\[
\begin{aligned}
K_{60:63}^{\rm FAf}(b)
={}&-\frac{31}{15b^2}
+\frac1b\left(\frac{282181}{5400}-\frac{8\pi^2}{9}\right)
-\frac{608549753}{972000}+\frac{9079\pi^2}{1620}+\frac{140}{3}\zeta(3) \\
&+b\left(\frac{355708601413}{58320000}-\frac{38149793\pi^2}{194400}
+\frac{13817}{270}\zeta(3)+\frac{229\pi^4}{81}\right)+O(b^2).
\end{aligned}
\]
见 [逐阶结果](../results/v20jetdbl_over_60_63.json)。合并时 \(b^{-3}\) 的 \(8/9\) 和 \(-8/9\) 消去，同时有限项的 \(\pi^4\) 及一次项的 \(\zeta(5),\pi^2\zeta(3)\) 也分别精确消去。

## 固定能量的角 Gram 分部积分

设能量为 \(x,y,r,s\)，角向量为 \(0,e,u,v\)，其中 \(e^2=1\)。记
\[
 E=u^2,\quad U=v^2,\quad R=(u-e)^2,\quad F=(v-e)^2,\quad Z=(v-u)^2,
\]
\[
 A=xrE+xy+yrR,\qquad T=xrE+xsU+rsZ,\qquad W=A+T-xrE+ysF .
\]
令 \(P=sU,\ Q=sZ,\ N=sF\)。若分母含 \(U\)，取 \(H=P\)，否则取 \(H=Q\)。固定 \(x,y,r,s\) 后，以 \(E,A,T,W,H\) 表示五个角变量，Jacobian 与 \(E\) 无关。令
\[
 G=4s^2\det\operatorname{Gram}(e,u,v)
 =4sEP+(1+E-R)(s+P-N)(sE+P-Q)
 -(sE+P-Q)^2-s(1+E-R)^2P-E(s+P-N)^2 .
\]
横向维数为 \(2+2b\)，故角密度正比于 \(G^{b-1}\)。固定 \(A,T,W,H\) 作全导数，
\[
 0=\int dE\,\partial_E(E^m G^b)
 =\int dE\,G^{b-1} J_m,\qquad
 J_m=m E^{m-1}G+bE^m\partial_E G .
\]
对一般的固定参数，实角积分区间的端点落在 \(G=0\)，可先在 \(\Re b>0\) 验证，再解析延拓。为保证其余积分的收敛，可独立正则化 \(A,T,W,H\) 和能量的幂，这些因子均与该导数对易。

每组原始分子乘 \(sH\)，记其和为 \(N_U,N_Z\)，原来的公共分母因此是 \(sHATW\)。因为 \(X_3-D_{03}-D_{13}-D_{23}=-1\)，转换后的分子不显含 \(s\)。把 Laurent 多项式中的 \(s,A,T,W,H\) 置零以挑出最高拓扑。这里的置零是代数取系数。记 \(L=x+y+r\)，得到
\[
  G_U|_{\rm cut}=-E^2 x^2(Er+y)L/y^2,\qquad
  G_Z|_{\rm cut}= E^2 rx L/y .
\]
实际 126 条分子给出
\[
 \left.N_{U,Z}\right|_{\rm cut}
 =-\frac{x(1+b)L}{2rE}
 \begin{cases}
 (b+4)E^2r^2+12Ery+8y^2 & (U),\\
 b E^2r^2+4Ery+8y^2 & (Z).
 \end{cases}
\]
\(Z\) 的 Gram 是单项式，\(J_{-2},J_{-1},J_0\) 可分别消去 \(E^{-1},1,E\)。\(U\) 的 Gram 多出一个一次因子，\(J_{-2},J_{-1}\) 只留下常数。写 \(\xi=rE/y\)，在最高拓扑商空间中即
\[
 \xi^{-1}\equiv-\frac{3b-2}{2b-2},\qquad
 \xi\equiv-\frac{2b-1}{3b-1}.
\]
因此唯一需要另外求的标量取作
\[
 {\cal M}(b)=\int d\mu\;\frac{x y\,(x+y+r+s)}{s^2 UATW}.
\]
其中 \(d\mu\) 是原 K3q;4 归一化测度。固定 \(\Sigma=x+y+r+s=1\) 后，它对应 \(X=(1,1,0,-2),D=(0,-1,0,0,0)\)，系数为 1。把切口的 \(L\) 替换为 \(\Sigma\) 所差的 \(-s\) 已放入余项。

## 切口外的精确重建

令 \( B=(1-b)(1-2b)(1-3b)\)，\(\alpha=b(1+b)(2b^2+5b+1)(1-2b)/2\)，在完整分子上计算
\[
 R_i=B N_i-\sum_m c_{i,m}J_m-\delta_{i,U}\alpha x y\Sigma .
\]
各行系数由三角消元确定，
\[
\begin{aligned}
 c_{U,-2}&=-2y^3(b+1)(2b-1)(3b-1)/(rx),\\
 c_{U,-1}&=-y^2(b-1)(b+1)(b+4)(2b-1)/(2x),\\
 c_{Z,-2}&=2y^3(b+1)(2b-1)(3b-1)/r^2,\\
 c_{Z,-1}&=2y^2(b-1)(b+1)(3b-1)/r,\\
 c_{Z,0}&=y(b-1)(b+1)(2b-1)(3b-1)/4 .
\end{aligned}
\]
[程序](../src/v20jetdbl_over.py) 将 \(R_i/(sHATW)\) 中的正次幂还原为原角变量，每个单项都会约掉 \(s,H,A,T,W\) 中至少一个因子。[中间表](../results/v20jetdbl_over_rows.json) 分成以下几块。

|保留的分母|记录数|计算|
|---|---:|---|
|无、\(A\)、\(T\)|17、89、85|无尺度为零|
|\(W\)、\(AW\)、\(TW\)|214、378、359|[高斯树](../src/v20jetdbl_over_tree.py)|
|\(AT\)|340|[双三体角积分](../src/v20jetdbl_over_mix.py)|
|\(ATW\)|405|[端点组余项](../results/v20endFAover.json)|

仅含 \(A\) 时，平移 \(v\) 后仅剩单个无质量分母及多项式。仅含 \(T\) 或不含三体分母时，探测器向量 \(e\) 只出现在分子，两个向量同时缩放的积分无尺度。以上三块均由维数正规化置零。

对于树上的 \(D_{02}^{-3}\)，原来的二重 Schwinger 参数核需乘 \(z_2 L_2/(2w_2)\)，其中 \(1/2\) 来自 \(1/\Gamma(3)\)。对于 \(AT\)，使用 [原角积分](v20jetmix.md) 的变量和四分量系统。由 Gauss 连续关系，
\[
 (m-b)A_{m+1}=-(2m-1-4b)(1-2z) C^{-1}A_m
               -(m-1-3b) C^{-2}A_{m-1}.
\]
取 \(m=2\) 即可覆盖第三重极点。新出现的 \(2-b\) 分母统一提到角积分外，原有连接矩阵和边界保持不变。

[合并程序](../src/v20jetdbl_over_sum.py) 把 [树结果](../results/v20jetdbl_over_tree.json)、[双三体结果](../results/v20jetdbl_over_mix.json)、[405 条余项](../results/v20endFAover.json) 相加后除以 \(B\)，再加 \(\alpha{\cal M}/B\)。这里
\[
 \frac{\alpha}{B}=\frac{b(1+b)(2b^2+5b+1)}{2(b-1)(3b-1)},
\]
故 [标量主积分](../results/v20edgemaster.json) 只需到常数项。该标量和 405 条余项分别由主积分、端点两个独立模块提供。

## 检验和复现

三个离切口有理数点同时检验原分子、完整全导数、标量归一化及重建后的余项，[逐点差](../results/v20jetdbl_over_identity.json) 均为零。另用整体 Schwinger 行列式重新求出树表编号 \(1,3,7,9,12,14\) 的全部 Laurent 系数，均与高斯树结果相同。六组包含 \(D_{02}\) 单边及 \(D_{02},D_{23}\) 相邻两边，覆盖三类有总质量的子拓扑。第三重角极点的两个角矩在三个点上用超几何函数直接核对，最大缩放误差 \(5.8\times10^{-62}\) 以下。全部 16 个高斯树表的 Newton 扇零斜率检查均没有潜在未调节面。

以下命令使用项目根目录和已有的外部模块结果。`v20jetdbl_over_tree.py` 会跳过已存在的树表编号，其余复现程序直接重算。

```powershell
$env:PYTHONPATH="$PWD\build\lib;$PWD\src"
$env:OPENBLAS_NUM_THREADS=1
python src/v20jetdbl_over.py
python src/v20jetdbl_over_tree.py
python src/v20jetdbl_over_mix.py
python src/v20jetdbl_over_sum.py
python tests/v20jetdbl_over_identity.py
python tests/v20jetdbl_over_check.py 1 3 7 9 12 14
```

[其它颜色的切口检查](../src/v20jetdbl_over_color.py) 单独提供。在第 60 组同类记录中，色号 0 和 1 的主积分系数在 \(b=0\) 为 4 和 \(-1\)，需 \({\cal M}\) 到 \(b^1\)。色号 2 和 4 的系数均带 \(b\)。这只是其它颜色的主积分需求分析，不包含它们的低拓扑求和。

另用 [线性角分子](../src/v20jetdbl_over_cycle.py) 独立审核了本和之外的第 124、126 组。将 \(D_{12}\) 写成 \(D_{02}+(D_{12}-D_{02})\)，同样拆 \(D_{03}\)。消掉一条边的项交给三类树积分，剩余环只含动量的一次式，其三次矩保留全部三种 Wick 配对。此时八个积分图均无零斜率奇异面，逐系数与原先修正面项后的结果相同，见 [124](../results/v20jetdbl_over_audit124.json) 和 [126](../results/v20jetdbl_over_audit126.json)。


## 接触项和其它分母组的核查

仅有 \(A\) 且含 \(D_{23}^{-1}\) 的项，若从 \(W^{-1-\eta}\) 消去 \(W\) 得到 \(W^{-\eta}\)，仍须检查 \(u\to\infty\) 的零斜率面。对本节的 FAf 89 条和其它颜色共同采用 [Schwinger 行列式复核](../results/v20jetdbl_gram_contactcheck.json)，本节三张表均没有额外接触项。其它三色的非零面见 [单独说明](v20jetdbl_gram.md)。

第 114 组的 [能量 Euler 线性化](../src/v20jetdbl_over_euler.py) 比第 124、126 组多保留一个 \(\Sigma^{-1}\) 因子，包含角分母的环和三个树形余项相加后与原结果 [逐阶相同](../results/v20jetdbl_over_audit114.json)。另将 Euler 分解本身产生的三棵树逐项 [独立求解](../tests/v20jetdbl_over_forest_check.py)。其中两棵固定 Schwinger 参数后取完整 Wick 矩，再用两个能量比率和 225 维末轴计算。另一棵采用整体 Schwinger 行列式。[三个逐阶差](../results/v20jetdbl_over_audit114trees.json) 均为零。

[Newton 扇核查](../tests/v20jetdbl_over_fan.py) 还覆盖第 53 至 55 组原始 FAf 的三分量角系统。在可能发散的射线上只有 \(S\to0,\ Q\to\infty,\ S Q\) 固定时出现形式上的零特征值。由 \(J_{ij}\) 的积分定义取 \(\omega=O(1)\) 或 \(\omega=\sqrt Q\,\omega'\)，大 \(Q\) 的物理解仅含 \(Q^0,Q^{-4b}\) 两支，分别对应射线的 \(b\) 斜率 1 和 5。形式上的 \(Q^b\) 支并不出现在物理解中。

