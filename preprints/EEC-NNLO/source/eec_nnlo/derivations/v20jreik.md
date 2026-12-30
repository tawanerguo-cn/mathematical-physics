# 一圈三重共线的单内边与两条线性分母

[解析小计](../results/v20jreik.json) 覆盖 FFF、FFA、FAA 共 117 个原始 `(color,E,N)` 键。采用 [裸 RV 正向系数](v20rvjet.md) 的定义，`A3_RV_b` 已含三个测量、Born 归一化及公共因子，展开参数为 \(b=-\epsilon\)，保留到一次项。用 \(\alpha_s/(4\pi)\) 表示喷注函数时还需乘 16。这里不再另加旧的 split、isolated 或任何数值小计。

|圈掩码 N|FFF|FFA|FAA|
|---|---:|---:|---:|
|0,3,11|0|2|8|
|0,3,15|6|5|0|
|0,3,11,15|6|8|5|
|0,1,3,11|4|4|9|
|0,1,3,15|6|13|9|
|0,1,3,11,15|6|13|13|
|合计|28|45|44|

三色 \(b^{-6},b^{-5}\) 均为零，\(b^{-4}\) 系数依次为 \(0,13/96,-11/128\)，\(b^{-3}\) 系数为
\[
 -\frac7{48},\qquad -\frac{803}{288}+\frac{\pi^2}{12},\qquad
 \frac{16181}{7680}-\frac{\pi^2}{12}.
\]
更低极点、常数及一次项见表内各色完整表达式，\(b^1\) 乘负号即为 \(\epsilon^1\)。各色还需与本表以外的 RV 拓扑合并。

## 用一个 Euler 参数处理全部圈积分

令 \(x+y+r=1,\ t=x+y,\ u=y/t\)，并把 Feynman 参数写作 \((a,c,d)\)，分别对应 \((0,1,3)\)。软链为 \((0,3)\) 时去掉 c。内二次型为 \(p a d\)，两条线性分母满足
\[
 \Lambda_{11}=t a+y c,\qquad \Lambda_{15}=a+(1-x)c+r d=\Lambda_{11}+r.
\]
把 \(p^{b-A}\) 留给角积分。若两条分母幂为 \(U,V>0\)，对第一条作部分分式得到
\[
 \sum_{h=0}^{U-1}(-1)^h\binom{V+h-1}{h}r^{-V-h}\Lambda_{11}^{h-U}
 +(-1)^U\sum_{h=0}^{V-1}\binom{U+h-1}{h}r^{-U-h}\Lambda_{15}^{h-V}.
\]
每个原始项的阶乘由标量表提供。

记 \(L=1+\nu_a-A,\ n=1+\nu_d-A,\ m=1+\nu_c\)，无 c 时取 \(m=0\) 并略去其 Gamma 因子。对一条分母的第 k 次幂，设 \(D=L+m+n-k\)，取 \(\Lambda=\lambda\sum_i h_i\alpha_i\)，则带圈归一的积分为
\[
 \frac{\Gamma(A-b)\Gamma(L+b)\Gamma(m)\Gamma(n+b)}
 {\lambda^k\Gamma(k)\Gamma(D+2b)}
 \int_0^1 z^{k-1}(1-z)^{D+2b-1}
 \prod_{i=a,c,d}\left[1-(1-h_i)z\right]^{-l_i}\,dz,
 \qquad l=(L+b,m,n+b).
\]
该式由线性分母与 \(\sum\alpha_i=1\) 合并、再作 Dirichlet 积分得到，超出收敛区域时取解析延拓。对 11 取 \(\lambda=t, h=(1,u,0)\)，对 15 取 \(\lambda=1,h=(1,1-x,r)\)。展开 \(z^{k-1}\) 后，剩余的非整数幂只有
\[
 \phi_{11}=(1-z)^b,\qquad \phi_{15}=(1-z)^{2b}(1-tz)^{-b}.
\]
定义 \(Y_q=-bq\int_0^1\phi(z)\,dz/(1-qz)\)。11 只需 \((1,Y_{1-u})\)，15 只需 \((1,Y_t,Y_x)\)。[圈约化代码](../src/v20jreik.py) 把所有整数移位递推到这两个基。具体地，写 \(W_i=1-q_i z,\phi=\prod_i W_i^{b d_i}\)，其中 \(q_0=1\)。对 \(k>1\)，在积分中求 \(\partial_z(\phi W_i^{1-k})\) 得
\[
 q_i(k-1-bd_i) I(W_i^{-k})
 =-1+\sum_{j\ne i} b d_j q_j I(W_i^{1-k}/W_j),
 \quad I(f)=\int_0^1\phi f\,dz .
\]
常数 \(-1\) 来自下端。异根的乘积按分式分解处理。

11 的连接为
\[
 dY_{1-u}=b[(1+Y_{1-u})\,d\log u-Y_{1-u}\,d\log(1-u)] .
\]
令 \(s=u/(1-u)\)，换元 \(w=1-z\) 后直接有 \(Y=-b\int_0^1 w^b/(s+w)\,dw\)。在 \(u\to0\) 处，常数支和 \(u^b\) 支分别给出 \(-1\) 与 \(\Gamma(1+b)\Gamma(1-b)\)，两者都需计入切向基点初值。15 采用 [三分量连接](../src/v20jpent_eik.py) 的 eikmat，在 \(t\to0\) 的初值为 \((1,0,0)\)。

## 角积分与两层能量积分

[角积分程序](../src/v20jpent_kummer.py) 的能量顺序为 \(X=(r,y,x)\)，对应内边 \((p,q,f)\)。三测量的程序编号 \(j=0,1,2\) 分别表示 12、02、01，角积分的整数幂是 \((\mathrm{core}_0-A,\mathrm{core}_1,\mathrm{core}_2)\)，乘 b 的斜率依次为
\[
 (1,0,-3),\qquad(1,-3,0),\qquad(-2,0,0).
\]
能量的共同斜率为 1，测量选中的两腿各加 3 并附上一次整数幂。由 \(dx\,dy=t\,dt\,du\) 补一个 t。因存在整数幂 \(-2\)，相关 Kummer 函数还要使用
\[
 a M(a+1,h,z)=(h-a)M(a-1,h,z)+(2a-h+z)M(a,h,z).
\]
角基共七个分量。与圈基取张量积后，11、15 的维数分别为 14、21。

[能量约化](../src/v20jreik_solve.py) 先积 u，再积 t。第一层根为 \(0,1,1/t,1-1/t\)，根差只产生第二层的 \(0,1,2\)。这两层每层都用 \(b\int F(s)\,ds/(s-q)\) 为基。对任意非简单极点，分部积分所用的矩阵在 \(b=0\) 可逆，故使用精确有理截断级数。原始有理系数最低阶经检查为 \(-3\)，右移三阶后的第 n 项和权 h 的周期给出 \(b^{n+h-5}\)，所以最高需要权六。第二层的 2 在反向积分 \(t\mapsto1-t\) 下变为 \(-1\)，用 [交错和关系](../src/moments_euler.py) 逐阶消元。权六有一个自由常数，保留符号进行计算，核验最终各色各 N 均不含该符号。没有用数值拟合。

## 检验与复算

[检验脚本](../tests/v20jreik_test.py) 从区域张量表重新标量化，117 族合并后的 3712 个非零多项式与输入表逐一相等。每个 N 按三测量和实际存在的分母分别核对。对可用另一套 Gauss 坐标求解的 \(N=(0,1,3,11)\) 的 FAf，所有 Laurent 系数与[独立解析表](../results/v20rvjet_FAf_tri.json) 相等，FAf 仅作检查。

另在两个实 b 点对每个圈核直接积 \((a+c,a/(a+c))\)，用 Jacobi 权处理端点。合计 68 个比较（包括下述收缩的两类附加参数），最大 \(|v-w|/(1+|w|)\) 为 \(1.36\times10^{-12}\) 以下。角部分用无质量横向泡图的 Gamma 商和未作整数移位的 Kummer 积分比较 54 项，最大归一差低于 \(4.15\times10^{-13}\)。这些数值检验的是相应子积分，未对全部 Laurent 小计作独立高精度数值重算。

在 eec_nnlo 目录执行

~~~powershell
$env:PYTHONUTF8='1'
$env:PYTHONDONTWRITEBYTECODE='1'
$env:PYTHONPATH="$PWD\build\lib;$PWD\src"
$env:OPENBLAS_NUM_THREADS='1'
$env:OMP_NUM_THREADS='1'
python src/v20jreik_run.py
python tests/v20jreik_test.py
~~~

[汇总脚本](../src/v20jreik_run.py) 单独传入 0、1、2 可只重算某一测量，传入 join 则从六个分母与测量子表重建主表。

## 单列的五边形收缩

[收缩程序](../src/v20jreik_cut3.py) 对 \(N=(0,1,3,7,15)\) 消去掩码 7 后的三角调用同一 15 基。该项由 [fullterms](../src/v20jpent_full.py) 给出，含 Gram 负一次位移和直接张量收缩。部分显式系数始于 \(b^{-4}\)，故这里右移四阶。两次分部积分后逐项检查最低保留系数可以再除一个 b，仍只需权六。用原有两个 FAf 五边形的三种测量逐阶比对。运行 `python src/v20jreik_cut3.py` 可得到[按颜色与 E 列出的收缩结果](../results/v20jreik_cut3.json)。这里仅含 fullterms 的第 3 号收缩，未包含 primitive 的余项。其原始键属于五边形，不能计入上面 117 族的表。
