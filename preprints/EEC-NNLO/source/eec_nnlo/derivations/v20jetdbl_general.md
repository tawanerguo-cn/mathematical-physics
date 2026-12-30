# 多根末轴的精确收缩和穿越检验

这里取 \(b=-\epsilon\)。程序返回的是乘总体因子前 \(b^0,\ldots,b^K\) 的系数。用项目的 `normalise(V,n)` 恢复 \(n\) 条射线的约定。两个实际计算均保留到归一化后的 \(b^1\)。

## 两个实际结果

|来源|进入末轴的维数|原字母|精确收缩后活跃的根|非零项数|正轴检验|
|---|---:|---|---|---:|---|
|`Star`，\(I=(13,15),p=(2),J=(6,14)\)，色号 0|320|\(0,1,-1,1/2\)|\(0,1,-1\)|230|29 个留数恒等式全为零|
|`v20jetF13_six`，mode 0，色号 0|840|\(d,1+d,1+2d,1+3d+3d^2\)|\(0,-1,-1/2\)|197|无内点极点|

非零项按 \((b\text{ 的幂},\text{有序词},\text{输入周期基序号})\) 计数。四根例中任何位置含 \(1/2\) 的词都消失。二次例中任何位置含 \(1+3d+3d^2\) 的词都消失。两个结论直接来自有理矩阵乘法，无需数值猜测。二次例只算了原正扇区拆分中的一个扇区，不能将其单独代入完整图的求和。

四根例的首项为
\[
 b^{-1}\left[-\frac{32}3\zeta(3)-\frac5{18}+\frac{4\pi^2}3\right].
\]
归一化后所有系数均与 `results/v20jthirteen_FFF.json` 中 id 119 的独立分式拆分结果相等。二次例的首两项为
\[
 \frac{1}{18b^3}+\frac1{b^2}\left(\frac{3535}{216}-\frac{95\pi^2}{54}\right).
\]
两个例子的全部系数分别在 `results/v20jetdbl_general_jr.json` 和 `results/v20jetdbl_general_quad0_0.json`，含归一化前的 raw 和归一化后的 b。

## 收缩公式

设输入列满足
\[
 d\Phi=b\sum_i M_i\,d\log(q-a_i)\,\Phi,\qquad
 \operatorname{Reg}_{q=0}\Phi=C,\quad a_0=0 .
\]
\(C\) 的第 \(z\) 列自带 \(b^{w_z} Z_z\)。记 \(M_\Sigma=\sum_i M_i\)，\(D_0,D_\infty\) 为 \(M_0,M_\Sigma\) 的 Drazin 逆，\(P_j=I-M_jD_j\)，其中 \(M_\infty\) 在此式中指 \(M_\Sigma\)。原高阶极点已降成射线积分的行块 \(h_i\) 和右端行块 \(h_\infty\)，缺块视为零。定义
\[
 u=h_\infty P_\infty-\left(\sum_i h_i\right)D_\infty,\qquad
 v=u+h_0 D_0,\qquad H_i=h_i+uM_i .
\]
末轴的物理标量等于
\[
 v C+\sum_{\ell\ge1} b^\ell\!\!
 \sum_{i_1,\ldots,i_\ell}
 H_{i_1}M_{i_2}\cdots M_{i_\ell}C\,
 \operatorname{Reg}G(a_{i_1},\ldots,a_{i_\ell};\infty),
 \qquad \omega_a=\frac{dq}{q-a}.
\]
这是把右端解 \(C+\sum_i M_i\, b\int\omega_i\Phi\) 代回边界修正后逐词展开。将每个词在中点分开，左侧按行、右侧按列同时延长，最后相乘。总幂 \(p+\ell+w_z>K\) 的项可直接去掉。实现还检查 \(K-p_{\min}\) 不超过输入周期表的可用权重，避免静默截断。

对于 \(a=1\) 的表面奇点，按每个幂 \(k\) 和每个前缀 \(u\) 验证
\[
 \sum_{w,z} c_{k,(u,1,w),z} Z_z\,\operatorname{Reg}G(w;1)=0 .
\]
这里按字母的每一次出现拆词，因此也覆盖重复极点产生的各次对数。穿越取上半平面绕行，跨点对数增量为 \(-i\pi\)。本例 29 个恒等式经交错 Euler 和精确约化全部为零，最终虚部也逐阶为零。
对于 \(0,-1,-1/2\)，令 \(q=t/(1-t)\)，三个微分分别为 \(\omega_0-\omega_1,-\omega_1,\omega_{-1}-\omega_1\)。若根为 \(0,-1,-2\)，令 \(q=(1-t)/t\) 并反向积分。两种方向均有数值对照。

## 高阶极点和二次因子

线性因子情形直接对物理行做分部积分。例如 \(n\ne-1\) 时把行 \(V\) 变成
\(bV[(n+1)I+bM_i]^{-1}\)，再对剩余交叉分母作部分分式。多项式部分用 \(M_\Sigma\) 置换 \(M_i\)。这里逆矩阵只表示关于 \(b\) 的有限几何级数，实际只做行乘。零本征值有 Jordan 块时保留 Frobenius 展开中右乘端点留数的各幂，每升一次幂伴随一次 \(b\) 移位。

一般情形保留平方自由且两两互素的有理多项式 \(f_j\)，尾部微分用 \(d\log f_j\)。设 \(m=1-n<0,\ 0\le k<\deg f_i\)，要求约化 \(q^k f_i^{-n}\)。先在 \(\mathbb Q[q]\) 中解
\[
 R f'_i=q^k+S f_i,\qquad \deg R<\deg f_i .
\]
于是
\[
 \begin{aligned}
 d(R f_i^m\Phi)={}&q^k f_i^{m-1}(mI+bM_i)\Phi\,dq\\
 &+f_i^m\left[R'I+S(mI+bM_i)+bR\sum_{j\ne i} M_j f'_j/f_j\right]\Phi\,dq .
 \end{aligned}
\]
右侧第二行只含更低的极点，最终首字母为 \(q^k dq/f_i\)，尾字母为 \(d\log f_j\)。端点级数使用 Newton 和 \(\sum_{\alpha:f_j(\alpha)=0}\alpha^{\pm k}\)。右端的留数用 \(\sum_j\deg(f_j) M_j\)。

计算 \(YP_0+ZD_0\) 时只需矩阵 \(T\) 在行 \([Y;Z]\) 所生成空间上的零化多项式。先在若干列上找低次关系，再以完整有理矩阵验证 \([Y;Z]p(T)=0\)。若 \(p(t)=t^r g(t),\ g(0)\ne0\)，则
\[
 D(t)=t^r\big[(t^{r+1})^{-1}\bmod g(t)\big],\qquad P(t)=1-tD(t).
\]
纯幂零时 \(D=0\)。有理求解器的搜索上限暂为 80 次，超限会显式报错。840 维例两端的 \(r\) 为 3 和 1。

## 额外字母存活时

`v20jetdbl_general_gpl.RayGPL` 把每个字母存成按升幂排的有理多项式对 \((P,Q)\)，即 \(P(q)dq/Q(q)\)。因 \(Q\) 平方自由且 \(\deg P<\deg Q\)，该字母等于
\[
 \sum_{Q(a)=0}\frac{P(a)}{Q'(a)}\omega_a .
\]
故结果是指定路径的有限 GPL 精确式。如果非标准字母留下且内点有极点，程序对所有前缀作 35 位数值穿越检验。检验不通过会报错。通用数值检验不能代替代数消去的证明，上面两个物理例子均未依赖这一检验。

数值方法先令 \(q=t/(1-t)\)，在正实轴奇点处分段，局部对数取 \(\log|t-t_0|\)，在相邻段匹配有限部。递归细分至每个半段长度小于该端到最近其他奇点距离的 0.6 倍。令局部坐标 \(z\) 从端点到中点，单字母写为 \(N(z)dz/[zD(z)]\)，其中 \(D(0)=1\)。按微分式 \(zD\partial_z F_w=N F_{\rm tail}\) 逐幂解出 \(z^n(\log z)^k\) 的系数，反转右半段并用 Chen 拼接公式合并。当前数值实现要求 SymPy 能给出所需多项式的全部单根。`numeric(V,dps=35)` 会在多个系数间复用同一组子词。

## 复现和核对

```python
from v20jetdbl_general import prepare, close, normalise
from v20star import Star
args = prepare(((13,15),(2,),(6,14)), (4,1,9,3,0), True, mode=Star, col=0)
V = close(*args, show=True)
ans = normalise(V, 5)
```

也可以直接使用 `v20last.prepare` 产生的五元组。`v20jetdbl_general.prepare` 使用左行递推，避免在最后构造完整单位矩阵后再作逐阶传播。若已有末轴前的原始表，用 `from v20jetdbl_general_quad import integrate` 后调用 `integrate(H,A,C,Z,j=8,show=True)`。此处 \(j\) 是最后变量的下标，\(A\) 的幂次顺序与 `Set(H).keys` 相同。

在项目根目录按以下顺序可直接复核，不依赖前面各轴的大缓存。

```powershell
$env:PYTHONPATH="$PWD\build\lib;$PWD\src"
$env:OPENBLAS_NUM_THREADS=1
python src/v20jetdbl_general_replay.py
python tests/v20jetdbl_general_check.py
python tests/v20jetdbl_general_compare.py
```

回放读 `results/v20jetdbl_general_certificate.json.gz`，其中保存两例的输入周期、连接矩阵和物理行。回放检查精确收缩、活跃字母、穿越计数以及归一化前后的系数。`compare` 从四根例的真实分子重新计算，改用多项式求解器重做末轴，与线性求解器的全部 8 个系数比较，逐项差为零。

从上游重新生成证书时先运行 `src/v20jetdbl_general_prepare.py`、`src/v20jetdbl_general.py`、`src/v20jetdbl_general_input.py`、`src/v20jetdbl_general_quad.py`，再运行 `python src/v20jetdbl_general_replay.py --make`。840 维例的第一阶段读取 `v20jetF13_six.calc(0,0,stop=5)` 产生的上游表 `build/v20jetF13/v20jetF13s_0_0_5.gz`。该表是本次计算的共享输入，证书仅复现它经末轴分部积分后的计算。

小规模独立检验记录在 `results/v20jetdbl_general_checks.json`。两端幂零例通过原 `forward` 对照及 Mellin 公式
\[
 b^2\operatorname{FP}\int_0^\infty q^{-2}\log q\,(1+q)^{-b}dq
 =b^2[s^1] B(s-1,1+b-s)
\]
核对至 \(b^6\)。故意保留二次因子的标量例给出
\[
 \int_0^\infty\frac{dq}{(1+3q+3q^2)^n}
 =\frac{n\pi}{3\sqrt3}-(n-1),\qquad n=1,2 .
\]
两者数值差均小于 \(10^{-36}\)。正实轴例
\(\operatorname{Reg}\int_0^\infty \log(2q)\,dq/(q-1/2)=\pi^2/3+\log^2(2)/2\) 通过检验，去掉对数后留下的真实极点则被程序拒绝。

