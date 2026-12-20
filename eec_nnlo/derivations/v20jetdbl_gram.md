# 第 60 组其余三色的 Gram 低拓扑

[结果表](../results/v20jetdbl_gram_low.json) 分别收录色号 0、1、2，输入为 `v20endFASred.read(c)` 中 \(I\ne(7,13,15)\) 的全部记录。各幂以 \(b=-\epsilon\) 书写，包含本节说明的两类接触项。这里的 b 字典是**除以 \(B=(1-b)(1-2b)(1-3b)\) 之前**的分子，须与仍含三个分母的余项一起除以 \(B\)，再加各色主积分倍数。

|色号|含 \(W\) 的树|\(AT\)|仅 \(T\) 且存在尺度|直接无尺度，另审计接触项|总记录数|
|---|---:|---:|---:|---:|---:|
|0|1075|448|36|199|1758|
|1|1381|611|49|286|2327|
|2|1829|932|53|427|3241|

角记号及 Gram 递推沿用 [FAf 的 126 条推导](v20jetdbl_over.md)。[两重三体核](../src/v20jetdbl_gram_mix.py) 的扩展、\(D_{02}^{-3}\) 高斯矩均沿用该推导。仅有 \(T\) 而含 \(R^{-1}\) 的两类 \((1,2),(2,4)\) 角分母不能按无尺度处理。交换腿 2、3 后送入 [单质量卷积](../src/v20jetdbl_leaf.py)。两种能量积分次序完全相等。独立地保留 \(W^{-\eta}\)，在 Schwinger 比值 \(u\to\infty\) 的面上取留数，把规中 \(y\) 写成 \(Y/(1+u)\)。[独立面法](../tests/v20jetdbl_gram_leafcheck.py) 与卷积逐色相同，且其余 \((13,)\) 及 \(I=()\) 的无尺度表没有额外面贡献。

## 两种面项

当 \(I=(7,15)\) 时，色号 1 和 2 各有 \((0,4),(4)\) 两组零斜率面。端点留数均为零，但逐轴有限部与统一的 \(u^{-\eta}\) 正规化之间仍有有限差。取射线 \(q_i=Q_i u^{-v_i}\)，若消元顺序中最后参加缩放的坐标为 \(q_j\)，则用该坐标截断所取的有限部与 \(u\) 截断的差由 \(-v_j\log(Q_j/Q_g)\) 加权的面项决定，\(g\) 为原能量规的基准腿。这里 \(|v_j|=1\)。计算采用 `v20jseven_face.match`。[第二规检验](../results/v20jetdbl_gram_check.json) 改变能量规和最后缩放坐标，两色各两组完全一致，其中 \((4)\) 在第二顺序直接把 \(u\) 放在最后一个参与缩放的位置，补偿为零。这部分已包含在 `u_face_correction_included`。

当 \(I=(7,)\) 时，直接令总质量分母的幂为零后会出现无尺度积分。Gram 降阶时固定 \(W\)，若原分母取 \(W^{-1-\eta}\)，消去 \(W\) 的相应项要保留 \(W^{-\eta}\)。其 \(1/\Gamma(\eta)\) 因子可与 \(u\to\infty\) 的 \(1/\eta\) 极点相乘留下有限项。用 [接触项程序](../src/v20jetdbl_gram_contact.py) 对每张表寻找零斜率面，按 \(1+u\) 缩放角图中的三个相应变量，取 \(u^{-1}\) 系数，之后积分。色号 1 和 2 也只在 \((0,4),(4)\) 有贡献。色号 1 首项为 \(-1/(3b^4)\)，色号 2 首项为 \(1/(6b^3)\)，均未除 \(B\)。这部分已包含在 `cancelled_W_contact_included`。另以 [直接 Schwinger 行列式](../tests/v20jetdbl_gram_contactcheck.py) 复算，连同 FAf 共 21 组 642 条，[逐阶差均为零](../results/v20jetdbl_gram_contactcheck.json)。

下列复现命令依赖上游三色余项表，并使用与原项目相同的 Python 路径。树表自动跳过已经完成的编号。

```powershell
$env:PYTHONPATH="$PWD\build\lib;$PWD\src"
$env:OPENBLAS_NUM_THREADS=1
python src/v20jetdbl_gram_tree.py
python src/v20jetdbl_gram_tree.py leaf
python src/v20jetdbl_gram_mix.py
python src/v20jetdbl_gram_contact.py
python src/v20jetdbl_gram_low.py
python tests/v20jetdbl_gram_check.py
python tests/v20jetdbl_gram_leafcheck.py
python tests/v20jetdbl_gram_contactcheck.py
```

