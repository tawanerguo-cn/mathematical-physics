# 纯色五体实辐射的全色核与 PP 分母子族

## 1. 约定和范围

沿用[约定](conventions.md)并取 \(Q^2=1\)。相对 Born 截面，角变量为 \(z=(1-\cos\chi)/2\)，使用 \(dz\) 的绝对 Jacobian 2，系数乘 \(a^3=(\alpha_s(Q)/(2\pi))^3\)。末态为 \(1_q,2_{\bar q},3_g,4_g,5_g\)，矢量流全取向平均，味电荷与 Born 相消，四维物理极化。定义
\[
 d\Pi_5=(16\pi^2)^3 d\Phi_5/\Phi_2=32768\pi^7d\Phi_5,\qquad
 J_5(z)=\sum_{i<j}\frac{x_i x_j}{2}\delta(z-y_{ij}/(x_i x_j)),\quad
 y_I=(\sum_{i\in I}p_i)^2 .
\]
这里给出整个 \(q\bar q ggg\) 在分辨相点的三个剥色树平方，以及指定有理分母子集的 \(12\) 测量解析投影。完整 RR 单独有红外发散。以下只在四维作代数提取，未做 UV、IR 减除，也未据此丢弃 CDR 中与极点相乘的维数依赖。与直接计算 \(C_F^3\) 的图对存在覆盖，不能重复相加。

## 2. 六个色序振幅和归一化

设 \(\sigma\in S_3\) 排列三条胶子，树振幅剥去电磁因子后为 \(g_s^3\sum_\sigma T^{a_{\sigma_1}}T^{a_{\sigma_2}}T^{a_{\sigma_3}}J_\sigma\)。
[独立实现](../src/pure5_bg.py) 对连续字 \(S\) 以 \(P_S\) 记动量和，单字 \(U_i=\varepsilon_i\) 取两个物理横向偏振。递归
\[
\begin{aligned}
 P_S^2 U_S={}&-\sum_{S=AB}
 [(U_A\!\cdot U_B)(P_A-P_B)+2(U_A\!\cdot P_B)U_B-2(U_B\!\cdot P_A)U_A]\\
 &+\sum_{S=ABC}[2(U_A\!\cdot U_C)U_B-(U_A\!\cdot U_B)U_C-(U_B\!\cdot U_C)U_A].
\end{aligned}
\]
分块非空、保序。两端费米子线的递推以 \(L_\varnothing=R_\varnothing=1\) 开始，
\[
 L_S=\sum_{S=AB,\ B\ne\varnothing} L_A\,(\gamma\cdot U_B)
   \frac{\gamma\cdot(p_1+P_S)}{(p_1+P_S)^2},\quad
 R_S=-\frac{\gamma\cdot(p_2+P_S)}{(p_2+P_S)^2}
 \sum_{S=AB,\ A\ne\varnothing}(\gamma\cdot U_A)R_B .
\]
取 \(J^\mu_\sigma=\bar u_1\sum_{\sigma=AB}L_A\gamma^\mu R_B v_2\)，此处允许空字。用 \(-g_{\mu\nu}\) 与四维费米子自旋和形成实对称矩阵 \(G_{\sigma\tau}=\operatorname{Re}\sum J_\sigma J_\tau^*\)。

记 \(n_{\sigma\tau}\) 为两种排序中相对次序相同的胶子对数。用
\(T^a_{ij}T^a_{kl}=(\delta_{il}\delta_{jk}-\delta_{ij}\delta_{kl}/N)/2\) 收缩三个颜色指标，除以 Born 颜色数 \(N\)，得
\[
 M_{\sigma\tau}=\frac{C_F}4\left(N^2\delta_{\sigma\tau}-n_{\sigma\tau}+1+N^{-2}\right).
\]
[代码](../src/pure5_check.py) 对每个矩阵元枚举八种 Kronecker 缩并并符号核验。\(g_s^6=(8\pi^2)^3 a^3\)，Born 自旋和 4，全同胶子 \(1/3!\)。由此
\[
 C_{q\bar q ggg}^{\rm raw}=\int d\Pi_5\,J_5(z)\,\frac{\sum_{\sigma\tau}M_{\sigma\tau}G_{\sigma\tau}}{192}.
\]
原程序测度 \(8192\pi^7d\Phi_5=d\Pi_5/4\)，若沿用其核，换到本页测度须再除 4。

## 3. 固定归档与交叉检验

[归档提取器](../src/pure5_archive.py) 使用与 [nsref.md](nsref.md) 相同的 EERAD3 2.0.0 提交和 SHA-256 校验。原文件 src/Zqq/treeZQ.f 第 121–3055、3059–6168、6172–11829 行依次为 A345、A345p、A345q。src/Zqq/sigZQ.f 第 766–802、823–840 行提供排列与权重。只取第一括号的三胶子通道。第二括号的四夸克一胶子末态包含额外贡献。三份角核分别有 \(438,665,1328\) 个分式块，共 24454 个分子单项。约定数字 345 为可重排的参数位置。在排序 \(a,b,c\) 上
\[
 A_{abc}=\tfrac18 G_{abc,abc},\quad
 P_{abc}=\tfrac18\sum_{\sigma,\tau:\,a\prec b}G_{\sigma\tau},\quad
 Q_0=\tfrac18\sum_{\sigma,\tau}G_{\sigma\tau}.
\]
第二项的 \(a\prec b\) 对两个字各自要求，对 \(c\) 的位置无限制。对称测量允许把源代码中部分重标号平均等价地换为全 \(S_3\) 平均。计算事件级核时使用全和 \(D=\sum A_{abc},P=\sum P_{abc}\)，\(Q_0\) 只取一次。于是
\[
 \frac{C_F}{96}\left[N^2D-P+(1+N^{-2})Q_0\right]
 =
 C_F^3\frac{Q_0}{24}
 +C_F^2 C_A\frac{P-3Q_0}{48}
 +C_F C_A^2\frac{D-P+2Q_0}{96}.
\]
[提取器](../src/pure5_archive.py) 的 casimirs(K,inv) 输入 kernels() 返回的第一项和 \(5\times5\) 不变量矩阵，按此顺序返回三列。不乘 \(J_5\)。这三个量只用于分辨相点。

- [12 组事件](../results/pure5_check.json) 逐一比较全部六个排序、三个函数。归档解析和原始 Fortran 动态库分别与独立电流相比，按 \(1+|\mathrm{ref}|\) 缩放最大偏差 \(8.49\,10^{-14}\) 和 \(8.52\,10^{-14}\)。\(N=2,3,4,7\) 加权核最大差 \(7.87\,10^{-14}\)，电流及逐胶子 Ward 余量最大 \(4.49\,10^{-15}\)。
- [有理事件](../results/pure5_rational.json) 直接用分数运算，三个剥色核为 \(182798532828/41925625,\ 267285398553/41925625,\ 22140635219343/10146001250\)。独立迹比较最大缩放差 \(1.29\,10^{-15}\)。
- [单未分辨检验](../src/pure5_soft.py) 以自建四体电流为参考。软胶子 \(k\) 在相邻 \(a,b\) 间时用 \(2p_a\cdot p_b/[(p_a\cdot k)(p_b\cdot k)]\)，全 Abelian 和取 \(a=1,b=2\)。\(qg\) 共线取相邻色序，用 \((1+u^2)/[(1-u)p_q\cdot k]\)，\(u=0.37\)。沿指定路径允许总动量变化，电流本身适用任意时间样总动量。[结果](../results/pure5_soft.json) 中软能量 \(10^{-8}\) 时最大相对差 \(2.58\,10^{-7}\)，夹角 \(5\,10^{-5}\) 时为 \(1.85\,10^{-4}\)，均随未分辨参数减小。

## 4. 一个无阻尼的 PP 分母子族

在上述**归档原分式分解**中保留分母只含 \(y_{2345}, y_{1345}, y_{345}\) 的全部块。三函数分别有 \(10,1,1\) 块，取全排列和。分子和重数见 [原始子表](../results/pure5_archive.json)，剥色之后见 [合并系数表](../results/pure5_pp.json)。这一子族依赖选定的分式分解，单独没有直接物理意义。这里只测量 \(12\)，记
\[
 x=x_1,\quad y=x_2,\quad g=zxy,\quad A=x-g,\quad B=y-g,\quad m=1-x-y+g .
\]
则三个分母是 \(1-x,1-y,m\)。分子中 \(y_{13},y_{14},y_{23},y_{24}\) 的依赖在排列和中严格消去。程序先保留这四个自由变量，只代入 \(y_{15}=A-y_{13}-y_{14},y_{25}=B-y_{23}-y_{24}\)，符号验证消去后才积掉三体反冲。两条测量腿的质心系相空间微元乘积是 \(xy\,dx\,dy\,dz/(256\pi^4)\)，余下 \(\Phi_3(m)=m/(256\pi^3)\)。故含 \(xy/2\) 后总测度为 \(x^2y^2m\,dx\,dy/4\)，其中 \(0<x<1,\ 0<y<(1-x)/(1-zx)\)。

部分块含 \(m^{-2}\)，在 \(m=0\) 有对数发散。此处乘 \(m^\lambda\) 且只作 **四维解析正则化**。按 \(g=zxy\) 展开分子，每项含一个系数和
\[
 I_{\alpha\beta abd}(\lambda)=\int dx\,dy\,
 \frac{x^{\alpha-1}y^{\beta-1}m^{1-d+\lambda}}{(1-x)^a(1-y)^b}.
\]
系数已含 \(1/4\)，\(d=0,1,2\) 是 \(m\) 的分母次数。该表的每行都属于这一形式。

令 \(k=1-z,\ c=1-d+\lambda,\ U=\alpha+1-a+c,\ V=\beta+1-b+c\)。取 \(p=x/(1-x),q=y/(1-y)\) 后 \(m=(1-kpq)/[(1+p)(1+q)]\)，区域 \(kpq<1\)。先把其余多项式系数中的 \(z\) 看作常量，仅对核的 \(k\) 做 Mellin 变换。先积 \(k\) 后积 \(p,q\)，得到
\[
 \widetilde I(s)=
 \frac{\Gamma(s)\Gamma(c+1)}{\Gamma(s+c+1)}
 \frac{\Gamma(\alpha-s)\Gamma(1-a+c+s)}{\Gamma(U)}
 \frac{\Gamma(\beta-s)\Gamma(1-b+c+s)}{\Gamma(V)} .
\]
本表可统一在 \(\operatorname{Re}s=5/2\) 反演。正的微小 \(\lambda\) 保证原积分收敛。由 Stirling 估计，该直线有指数衰减，可以逐阶取 Laurent 系数。

### 闭式反演

[计算脚本](../src/pure5_pp.py) 利用 Gamma 递推，将符号化的变换写成
\[
 \left(\frac{\pi}{\sin\pi s}\right)^2
 \left[
 \frac{R_{-1}(s)}{\lambda}+R_{\rm reg}(s)+R_{\rm sub}(s)
 +(\psi(s)+\gamma_E)R_{-1}(s)+O(\lambda)
 \right].
\]
\(R_{\rm reg}\) 收集 \(d\le1\) 项。对 \(d=2\)，把每项的留数乘
\[
 -H_{\alpha-a-1}-H_{\beta-b-1}
 -\sum_{i=1}^a\frac1{s-i}-\sum_{i=1}^b\frac1{s-i}
\]
再相加即 \(R_{\rm sub}\)。这直接来自对 \(\lambda\) 求导。仅 \(FAA\) 的 \(R_{-1}\) 非零。它在 \(s\) 上为多项式，其余表项除多项式外只需 \(1/(s-r)\)，\(r=-1,0,1\)。

定义 \(\mathcal T[f]=\int_{5/2-i\infty}^{5/2+i\infty}k^{-s}(\pi/\sin\pi s)^2f(s)\,ds/(2\pi i)\)。设 \(L=-\ln k\)，\(W=L\ln(1-k)-\operatorname{Li}_2(k)=\operatorname{Li}_2(z)-\zeta_2\)。向左闭合取 \(s=2,1,0,-1,\ldots\) 的留数给出
\[
 \mathcal T[1]=\frac{L}{k^2(1-k)},\qquad
 \mathcal T[s^n f]=(-k\partial_k)^n\mathcal T[f],
\]
\[
 \mathcal T\!\left[\frac1{s-r}\right]=
 k^{-r}\left(\frac{L^2}2+W+2\zeta_2\right)+
 \sum_{j=r+1}^2k^{-j}\left(\frac{L}{j-r}-\frac1{(j-r)^2}\right),
\]
\[
 \mathcal T[\psi(s)+\gamma_E]=
 \frac{-L^2/2-W-\zeta_2}{1-k}
 +\frac{\zeta_2}{k}+\frac{L+\zeta_2-1}{k^2}.
\]
最后一式在 \(s=-j\) 处用 \(\psi(-j+u)+\gamma_E=-1/u+H_j+u(\zeta_2+H_j^{(2)})+\cdots\)。求导时仍固定多项式系数中的 \(z\)，最后再代入 \(k=1-z\)。例如
\[
 [\lambda^{-1}]\,K_{FAA,12}^{\rm sector}
 =-\frac{z^2+6z-24}{12z^4(z-1)}
 +\frac{3z-4}{2z^5(z-1)}L .
\]
[完整闭式](../results/pure5_exact.json) 在 \((1,L,L^2/2,W,\zeta_2)\) 上给出所有有理系数。每个色列的三行依次为 \(\lambda^{-1}\)、单独收敛块、\(m^{-2}\) 块在这一调节下的常数项。后两行相加才是该子族在本调节下的常数项。

### 独立积分与局限

[实积分](../src/pure5_num.py) 不使用 Mellin 反演。改取 \(y=Yt,\ Y=(1-x)/(1-zx)\)。\(d=2\) 时对于 \(f(t)=t^{\beta-1}/(1-Yt)^b\) 做
\[
 (1-x)^\lambda\!\int_0^1(1-t)^{\lambda-1}f(t)\,dt=
 f(1)(1/\lambda+\ln(1-x))
 +\int_0^1\frac{f(t)-f(1)}{1-t}\,dt+O(\lambda).
\]
余项只含有理积分，最后一维对 \(x\) 数值求积。53 位工作精度下，[九个指定角度](../results/pure5_grid.json) 全部三行三色与闭式的最大绝对差为 \(7.43\,10^{-44}\) 以内。数值比较共用提取的分式表。它检查积分变换和常数，并不能补回原振幅中未提取的其他分母。没有把 \(\lambda\) 当作 \(\epsilon\)。求物理系数还需其余块、其余测量对、维数延拓、实虚切割和相应减除。

## 5. 复算

使用项目现成的固定归档。若本地已有原始 Fortran 动态库 build/nsref/rv.so，则同时检查它。仓库外的动态库不作为提取依据。首次解析时 [单项式前省略系数 1 的输入](../data/pure5_parse_failure.log) 触发错误，已对显式和隐式单位系数分别处理。[顶点相对符号诊断](../data/pure5_probe.log) 记录了变号后 Ward 不再成立的反例。

```bash
export PYTHONPATH=build/lib:src OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python src/pure5_archive.py
python src/pure5_bg.py
python src/pure5_check.py
python src/pure5_soft.py
python src/pure5_pp.py
python src/pure5_exact.py
python src/pure5_num.py
python tests/pure5_test.py
```

如需直接求值，在项目根目录用同样的 Python 路径运行

```python
from mpmath import mp
from pure5_num import closed
mp.dps = 60
print(closed("0.5"))
```

同一环境下 [完整复算](../data/pure5_replay.log) 的七个 JSON 均通过 [SHA-256 核对](../data/pure5_tables.sha256)。若动态库缺失，事件记录会省略 Fortran 对照，此时哈希自然不同。公式有显式小角高阶极点的相消，建议随角度减小增加保护位。这里的函数只返回 PP 分式子族。
