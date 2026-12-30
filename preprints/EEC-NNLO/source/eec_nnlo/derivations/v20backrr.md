# 背对背双实项的联合留数

本页记录[原始 Mellin 表](v20mellin.md)到[双实结果](../results/v20backrr_join.json)的过程，用于检验[最高对数](v20backsolve.md)。取 \(x=(1-z)/z,\ H=z^3 C,\ b=-\epsilon\)，以 \(y=1-z\) 表示最后的物理坐标。对 \(n=-1,0\)，
\[
 M=\int_0^\infty x^{2-\alpha}H(x)d\log x,\quad
 \delta=2+n-\alpha,\qquad\lambda=\delta+b-n .
\]
\(x^{n+mb}\log^j x\) 对应奇部 \((-1)^j j!/(\delta+mb)^{j+1}\)。令 \(b,\delta\) 同阶趋零。求 \(b^0\log^5 x\) 只需总次数 −6 的 Mellin 主部。对 \(n=0\) 先将 \(B(\lambda,3+4b)\) 的 \(1/(\delta+b)\) 提到外面。对 \(n=-1\)，Beta 的零阶为 \(1/3\)。双实的公共因子在原点为 \(1/2\)。

## 1　筛选同时取极限的面

给 \(d\log X\) 测度乘独立的单项式位移 \(X^\rho\)。在[角度负向表](v20backfan.md)中，轴 i 的起始整数幂为 \(L_i+n w_i\)，达到零幂的 Taylor 项对应的分母为
\[
 q_i=S_i b-w_i\delta+V_i\rho .
\]
只保留 \(L_i+n w_i\le0\) 的候选。对原始分母的共同法扇按不满足条件的顶点优先作拉取剖分。真正会同时贡献 k 个极点的面，可在未剖分的扇上按共用极小单项式的位集枚举；若最小公共面含非共振顶点，取相应拉取次序即可排除。随后对逐行的分子源作动态规划，先按单轴最低度再按共同估值筛选。[面枚举](../src/v20backface.py)和[源筛选](../src/v20backsel.py)保留满足必要条件的原始行。

对法向 Taylor 系数，先提出各多项式最低幂。令 \(f=\prod P_i^{a_i}\)。以任一未消去的源变量或法向变量 X 的坐标 j 求导，使用
\[
 u_j[X^u]f=\sum_i a_i\sum_v v_j P_{i,v}
              [X^{u-v}]\frac{f}{P_i}.
\]
[实现](../src/v20backjet.py)先消源，再消非负的法向幂，剩余变量的积分在正半轴。未剖分面有多于 k 条法向时，所有法向必须同时满足零幂。只含水平射线的贡献另查，[103 个集合](../results/v20back_horizontal.json)经筛选留下 20 个候选，源常数项均为零。

## 2　按面对齐调节

这是把单纯锥的 Laurent 项重新合并为较少正域积分的关键。对同一单纯锥有 r 个共振因子，将 \((b,\delta,\rho)\) 同时乘 t，\(t^{-k}\) 项形如
\[
 A(s)\big/\prod_{i=1}^r q_i(s),\quad s=(b,\delta,\rho),\qquad \deg A=r-k .
\]
取固定的 k 维位移空间 H，其中第一列沿角变量，其余列取一般整数。对 k 元子集 F，令
\[
 \pi_F s=s-H(V_FH)^{-1}q_F(s).
\]
在一般位置有
\[
 \frac{A(s)}{\prod_i q_i(s)}
 =\sum_{|F|=k}\frac1{\prod_{i\in F}q_i(s)}
      \frac{A(\pi_Fs)}{\prod_{i\notin F}q_i(\pi_Fs)}.                 \tag{1}
\]
证明是把 A 限制在 \(s+H\mathbb C^k\) 上。次数不超过 \(r-k\) 的多项式空间维数等于 \({r\choose k}\)，乘积 \(\prod_{i\notin F}q_i\) 在各交点的取值矩阵为非奇异对角阵。退化情形由一般位置延拓。对本计算只用在已筛掉纯水平高极之后的面。

在锥上选取 k 个法向及一组 y 轴以外的余坐标后，雅可比是所选法向在被替换列上的行列式的绝对值。将同一面的相邻锥合起来，余坐标遍历整个正域。人工切面若多出齐次自由方向，对应无尺度积分为零。每个真实面的权由[法向子锥](../src/v20backweight.py)的行列式除以其 \(\prod q_i\) 并求和。因为 H 包含角变量方向，余维的位移只须用
\(g=-H(V_FH)^{-1}S_F\) 的非角分量乘 b。应先在每个原分母族内求和再撤去位移。

## 3　数目与复核

* 次幂的 [415 个六维面](../results/v20backgamma_6.json)在两组位移下的首层全部为零。与六维面相接的五维面仍保留所需的一阶源因子。
* 对五维面，2,681 个可用[单项式换元和 Beta 递推](../src/v20backbeta.py)。一个变量若只剩一个二项式，按 \(d\log t\) 计有 \(\int t^a(1+t^h)^p d\log t=B(a/h,-p-a/h)/h\)，取 \(h>0\)。[其余 37 个](v20backexc.md)经过两次 Beta 降维和二维有理核求值。所有 Gamma 因子按共同 b 展开，余环的负幂在重组时检查。
* 两套位移的种子为 101、211。1,643 个面的中间表有变化，[合并程序](../src/v20backrr_join.py)得到的 281 个族逐一相等。首幂另有[173 个面、35 个族](../results/v20backrr_lead.json)。
* 物理次幂在最高总次数上等于 H 的次幂加两倍首幂，因为 \(z^{-3}x^{-1+mb}=y^{-1+mb}(1+(2+mb)y+\cdots)\)。对数平移和 \(mb\) 只影响下一层。按 FFF、FFA、FAA 顺序，裸双实的 \(y^0\log^5y\) 为 \(41/4,817/80,-2297/160\)，其余为零。另经[有序快度差](v20backrad.md)和[固定角负幂](v20backpole.md)核对。

从存档复算直接运行下列命令。全量重建时应先按源筛选生成 0–330、330–470、470–630 三段五维记录，按同样分段运行 v20backgamma，再按二维例外表的说明收齐缺项。区间右端不含在内。

~~~text
python src/v20backrr_lead.py
python src/v20backrr_join.py
python src/v20backsolve.py
python tests/v20_release.py
~~~
