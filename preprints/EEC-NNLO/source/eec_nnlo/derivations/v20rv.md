# 四体实虚图的三体内部角谱

沿用 [v4 圈图](v4loop.md) 和 [v18 四体角核](v18rv.md)。矢量流、Born 归一、CDR、\(Q=\mu=1,\ a=\alpha_s/(2\pi),\ b=-\epsilon,\ h=1+b\)。本节只算裸 RV 的一部分。

[v19 的 304 行](v19rv.md) 都有一条孤立腿 4，分母只含另三条腿。v19 已积的 912 个测量对全部含腿 4。本节测量三体内的 12、13、23，和那 912 对没有重叠。

|按外行的圈分母分类|行数|新增的行与测量对|
|---|---:|---:|
|泡、单尺度三角|144|432|
|两尺度三角|84|252|
|FFf 单质量盒，换标后的迹精确相消|4|12|
|[余下单质量盒，独立一张表](v20rv_box.md)|72|216|

[非盒内部表](../results/v20rv_manswer.json) 包含前三行共 696 对的 \(b^{-6},\ldots,b^0\) 系数。[全角接口](../src/v20rv_eval.py) 把这部分和 [盒图的 216 对](v20rv_box.md)、v19 的 912 对相加。至此分母带一条孤立腿的 304 行已覆盖全部测量对，[九角与 C 参数表](../results/v20rv_wanswer.json) 的 all_1plus3 字段给出三者之和。[端点矩](v20rv_wide.md) 分别给出维数调节和开角有限部的次序。整张裸 RV 表的进度为 \(1824/10002\)，尚缺 8178 对连通分母。部分和依赖原始行拆法。不要与另一条整色或全图路线重复相加。

## 一、把两类三角化为同一种三体被积函数

[原始行整理](../src/v20rv_table.py) 沿圈掩码链重排内部三条腿，将 Laplacian 下降和位移完全做完，保留全部三条跨边的标号。[有理表](../results/v20rv_table.json.gz) 的每行依次为颜色、掩码增量的腿数、下降数 \(m\)、圈参数指数 \(\nu\)、内部边的分母幂 \((01,02,12)\)、跨边遇到的内部腿（0 起）、三体总质量分母幂、D 的幂、有理系数。盒图的 FFf 行在这一步消失，保留三条跨边时已经为零。

任取内部测量对，重新编号为 12。令 \(s_{12},s_{13},s_{23}\) 除以 \(s_{123}\) 后为 \(p,t,v\)，所以 \(p+t+v=1\)。跨边只出现一次，交换 1、2 后只需考虑 \(s_{14},s_{34}\)。把这一因子外的原不变量函数记为 \(Y\)，其齐次次数为 \(-q,\ q=3-h\)。它在三体单位单纯形上的取值仍记 \(Y(p,t,v)\)。

一次下降项的圈参数指数为 \(A=N-2-m-b\)。若圈多项式是 \(\alpha_0\alpha_{N-1}p\) 或 \(\alpha_0\alpha_{N-1}\)，[第一条程序](../src/v20rv.py) 直接乘
\[
\frac{\Gamma(A)\Gamma(1+\nu_0-A)\Gamma(1+\nu_{N-1}-A)
\prod_{j=1}^{N-2}\Gamma(1+\nu_j)}
{\Gamma(N+|\nu|-2A)}
\]
和相应的 \(p^{-A}\) 或 1。对两尺度三角换标使 \({\cal F}=\alpha_0(\alpha_1 p+\alpha_2)\)，这里 p 也可指非测量内部边。令 \(i,j,k=\nu_0,\nu_1,\nu_2\)。先积 \(\alpha_0\)，再令 \(x=\alpha_1/(1-\alpha_0)\)，最后换 \(u=1-(1-p)x\)。[第二条程序](../src/v20rv_tri.py) 得到
\[
\frac{\Gamma(A)B(i+1-A,j+k+2-A)}{(1-p)^{j+k+1}}
\sum_{r=0}^j\sum_{w=0}^k
(-1)^{r+k-w}{j\choose r}{k\choose w}p^{k-w}
\frac{1-p^{r+w+m+b}}{r+w+m+b}.
\]
各项可有表观端点极点。以下先把指数视为独立参数，从绝对收敛区域作亚纯延拓。

## 二、只用三体的一个 Mellin 矩

令 \(\eta=2h+1,\ \kappa=q-\eta=2-3h,\ \lambda=2\eta-q=5h-1,\ L=4h-2\)。定义
\[
\alpha=\lambda-s,\quad \beta=\kappa+s,\qquad
I[f](s)=\int_{\Delta_2}p^{\alpha-1}t^{\beta-1}v^{\beta-1}Y(p,t,v) f(p,t,v)\,dp\,dt .
\]
下表给出三个函数 \(H_i(y)\) 的 Mellin 变换 \(\widehat H_i(s)=\int_0^\infty y^{s-1}H_i(y)dy\)。记 \(M=\Gamma(s)/\Gamma(\beta)\)。

| \(i\) | \(\widehat H_i(s)\) | \(l_i\) | \(d_i\) | \(k_i\) | \(e_i\) | \(w_i\) |
|---|---|---|---|---|---|---|
|0| \(M(\beta-1)I[p(1-v)/(tv)]\) | \(L+1\) | \(h+1\) | \(\kappa\) | 1 | 1 |
|1| \(M I[1]\) | \(L\) | \(h\) | \(\kappa\) | 0 | \(h\) |
|2| \(M I[\beta^2-s\beta(t+v)+s(s+1)tv]/\beta\) | \(L\) | \(h+1\) | \(\kappa+1\) | 0 | −1 |

令 \(\mathcal T_{a,d}f(x)=\int_0^1 t^{a-1}(1-t)^{d-1}f(xt)dt\)，
\[
R_i(y)=\mathcal T_{l_i,d_i}\!\left[(1+y)^{-k_i}H_i(y)\right],\qquad
V_i(u)=(1-u)^{e_i} R_i((1-u)/u).
\]
对 \(s_{14}\) 取 \(i=0\)，对 \(s_{34}\) 取 \(i=1,2\) 相加。完整的单项式开角答案是
\[
\boxed{
\frac{e^{-3\gamma_E b}\cos(\pi b)[z(1-z)]^b}
{2h\Gamma(h)\Gamma(4h-1)}
\sum_i w_i z^{-\eta-e_i}\,\mathcal T_{-e_i,4h-1}V_i(z) .}
\]
只需再乘入行的色系数和 D 多项式。这里的 \(Y\) 已含圈 Gamma 因子。下文给出不保留任何参数积分的求和方法。

### Mellin 变换的证明

先取 \(Y=s_{12}^{-F}s_{13}^{-M_1}s_{23}^{-N_1}s_{123}^{-g}\)，\(F+M_1+N_1+g=q\)。四个 Schwinger 参数分别为 \(f,m,n,w\)，每个参数的测度为 \(dx\,x^{a-1}/\Gamma(a)\)。在 [v15 第二节](v15gauss.md) 的未提出共同分母的单纯形坐标中，旁观腿的份额为 \(r,1-r\)，记 \(u=z\rho\)，
\[
K=(1-u)(1+r(w+m))(1+r(w+n))
+u[f+w+r(w+m)(w+n)] .
\]
一次跨边的负源微分后，\(s_{14},s_{34}\) 分别产生
\[
\eta(1-r)(1-u)(1+r(w+n)) K^{-\eta-1},
\qquad hK^{-\eta}-\eta u r(1-r)(w+m)(w+n)K^{-\eta-1}.
\]
角测度余下部分为 \(\Gamma(\eta)\rho^{\eta-1}(1-\rho)^{4h-2}[r(1-r)]^{h-1}d\rho\,dr\)，另乘方框式的公共因子。

先看无跨边微分的 \(\Gamma(\eta)K^{-\eta}\)。置 \(k=\eta-F,\ d=M_1+N_1+g,\ x=u/[u+(1-u)r]\)，则 \(k-d=-\kappa\)。先积 f，余下多项式是
\[
(1+rw)B+rB(m+n)+r A m n,\qquad A=u+(1-u)r,\quad B=1-u+A w .
\]
先后积 m 和 n，再换 \(\xi=1/(1+rw)\) 并作 Pfaff 变换，得到
\[
u^{-F}r^{-d}(1-u+u/r)^{-k}G(x),\quad
G(x)=\frac{\Gamma(k-M_1)\Gamma(k-N_1)}{\Gamma(k)\Gamma(g)}
\mathcal T_{2k-d,g}
\!\left[(1-x)^{M_1-k}{}_2F_1(M_1,k-N_1;k;x)\right].
\]
这已经是单尺度情形的独立算法。再换 \(r=u(1-x)/(x(1-u))\)，积分成为关于 \(1-u\) 的另一重 Euler 变换，详见 [直接递推](../src/v20rv.py)。

为处理一般齐次 \(Y\)，写 \(y'=(1-x)/x,\ G(x)=x^{F-\lambda}H_1(y')\)。将 Gauss 函数恢复为 Euler 积分，或在 \(G\) 的 x 系数中用一次 Beta 积分，得
\[
H_1(y')=\frac1{\Gamma(\kappa)}\int_{\Delta_2}
p^{\lambda-1}Y(p,t,v)\,[tv-y'p]_+^{\kappa-1}\,dp\,dt .
\]
一种显式换元取 \(v=(1-t)/(1+\xi t/y')\)，\(p=1-t-v\)，\(0<\xi<1\)。反向代入 \(H_1\)，先积 \(\xi\)，其结果为
\[
G(x)=(1-x)^{F-\lambda}\frac{\Gamma(\lambda-F)}{\Gamma(k)}
\int_0^1 t^{k-M_1-1}(1-t)^{k-N_1-1}
{}_2F_1(\lambda-F,k-N_1;k;-xt/(1-x))\,dt .
\]
对 Gauss 函数作 Pfaff 变换后按 x 的整次幂展开，逐项积 t 就恢复上式的 \(G(x)\)。对 \(y'\) 的 Mellin 积分立即给出 \(M I[1]\)。该恒等式先在各边幂独立且可积的区域建立，任意齐次有理幂函数可在三体内部用 Mellin 分解，再由亚纯性移到物理参数。下标 + 的幂在 \(\kappa<0\) 时按分布延拓。

跨边微分中的 \(w+n\)、\(w+m\) 对应 \(-\partial_vY,-\partial_tY\)，微分在恢复总质量的齐次函数上做。若 \(\eta\) 增一并施加 j 次上述微分，则 \(\kappa\) 平移 \(j-1\)，\(\lambda\) 平移 \(2-j\)。用 \(r\) 的幂并入 Euler 指数。把 \(I\) 还原为带 \(e^{-p-t-v}\) 的正锥积分再分部积分，二次微分给表内第 2 行。两个混合一次项的径向 Gamma 比都等于 s。第 0 行中，未微分的 Y 多乘 \(1+y'\)，相当于 Mellin 变换相加 \(s,s+1\) 两项。后一项恰消去 \(-\partial_vY\) 的径向项，余下两项用 \(p+t=1-v\) 合并。最后 \(y'=r(1-u)/u\)，代入即得方框。

## 三、反演与实际求值

[组合程序](../src/v20rv_mellin.py) 在单纯形上只需积 \(p^{a-1}t^{c-1}v^{d-1}(1-p)^{-m}\)，结果为
\[
\frac{\Gamma(a)\Gamma(c)\Gamma(d)}{\Gamma(a+c+d-m)(c+d-m)_m}.
\]
若 \(1-p\) 换成 \(1-t\) 或 \(1-v\)，置换对应指标。将整数位移用 Gamma 递推消去，每个 \(i\) 的 Y 只需分三组，分别对应无 \(b\) 次幂的边、测量边带 \(b\) 次幂、未测量边带 \(b\) 次幂。每一组的各色变换均为
\[
\widehat H_{i,c}(s)=P_c(s)\widehat W(s),\quad
\widehat W(s)=\frac{\Gamma(s)\Gamma(C+s)\Gamma(D-s)}{\Gamma(E+s) Q(s)} .
\]
C、D、E 在这里是辅助参数。取 D 为最靠左的右极点起点，Q 收集有理项分母的最小公倍式，必要时将 C 增大整数并给 Q 增添对应因子，使 \(\deg P_c< 2+\deg Q\)。固定 \(\theta=-y\partial_y,\ U(s)=s(C+s)Q(s),\ V(s)=(s+E-1)(D-s)Q(s)\)，则
\[
[U(\theta)-y V(\theta)]W=0,\qquad
W(y)=y^{-D}\sum_{n\ge0}\frac{(-1)^n y^{-n}\Gamma(D+n)\Gamma(D+C+n)}
{n!\Gamma(D+E+n)Q(D+n)}.
\]
级数在 \(y>1\) 取右极点留数，离开收敛域时仍由同一支延拓。\(y=1\) 的初值由交错级数的 Euler 变换给出。第 n 项在截断 N 时乘 \(2^{-N}\sum_{j=n+1}^N{N\choose j}\)。以 \(1/y\) 为变量，方程的有限奇点只在 0 和 −1，提出 \(y^{-D}\) 后原点解析，故映到 \(1/(1+y)\) 后在半径 1 内收敛。程序同时生成 \((1,\theta,\dots,\theta^{1+\deg Q})W\)，最后左乘 \(P_c\) 系数，避免逐个原始分子解方程。

[通用递推](../src/v20rv_fuchs.py) 使用 \(f'(x)=(A/x+B/(x-1))f(x)\)。定义 \(Y=\mathcal T_{a,d}f,\ W=\mathcal T_{a,d}[(x/(x-1))f]\)。对 \(Y,W\) 的新留数矩阵分别为
\[
\begin{pmatrix}A&B\\0&(1-a-d)I\end{pmatrix},\qquad
\begin{pmatrix}0&0\\A+aI&B+(d-1)I\end{pmatrix}.
\]
中点值可直接由矩递推得到。对 \(x=1/2\) 或 \(-1\) 置 \(J_n=\mathcal T_{a+n,d}[f(x)/(1-x)]\)，\(D_*=B-I\)，\(M_n=A+(a+n)I\)。对 t 分部积分给
\[
M_nJ_n=[(1+x)M_n+dI+x(I+D_*)]J_{n+1}
-x[M_n+D_*+(d+1)I]J_{n+2}.
\]
在 \(n=N,N+1\) 从 \(t=1\) 的 Taylor 级数取前 N 项，乘 \(B(a+n,d+j)\)，再向下递推至 0，得到 \(Y=J_0-x J_1,\ W=-x J_1\)。被展开的函数只在 t=0 和 \(1/x\) 可能有有限奇点，故系数至多多项式增长。被截去的尾项乘 \(B(a+N,d+j)\) 后至多为多项式乘 \(4^{-N}\)，向下递推的极限特征根为 \(1,x\)，在这些取值上至多增加多项式因子。出现表观共振时可先平移 a 再取常数。最外层 \(u=0\) 的物理解只含来自 \(l_i\) 和 \(D+k_i+n\) 的指标，均随 h 改变，固定整数共振来自未使用的其它解。数值程序使用逐渐减小的额外平移和多余保护位。详见 [Mellin 求值](../src/v20rv_tkernel.py)。

最后的 Fuchs 方程从 \(z=1/2\) 向两个端点逐步 Taylor 延拓，每步至多走到最近端点距离的一半。C 参数把 \(6z(1-z)\) 放在展开前。以 \(J_n=\int_0^{1/2}t^{a+n-1}(1-t)^{d-1} f(t)dt\) 记左半区矩，则
\[
(A+a+n)J_n=2^{-a-d-n} f(1/2)+(A+B+a+d+n)J_{n+1}.
\]
右半区交换两个留数与两个指数，按同一式递推。该表达式保留端点对 Laurent 常数的贡献。

## 四、复核与复算

- [单尺度验证](../results/v20rv_check.json) 在 \(h=3.37,z=1/2\) 使用独立的四重 Gauss–Jacobi 角积分。36 阶六色最大相对差 \(2.39\times10^{-5}\)，Fff 为 \(1.46\times10^{-11}\) 以内。早期核验程序的反冲系开角漏了 \((1-x)/(1-zx)\)，已按 [四体运动学](cdr_phase.md) 恢复为 \(Z=z\,m/[(1-zx)(1-zy)]\)。
- [两尺度验证](../results/v20rv_tcheck.json) 在 \(D=10\) 先除去 \(\Gamma(-b)\)，对原始未重排迹进行多项式圈积分，再直接积角。40 阶的 \(z=1/2,3/4\) 五色最大相对差分别小于 \(1.57\times10^{-7},3.06\times10^{-6}\)。该检验也包含 FFf 盒原迹零和。
- [单尺度另算](../results/v20rv_answer.json) 用三次 Euler 变换，未调用 Mellin 变换。与 Mellin 程序在 \(b=0.024,z=1/2\) 和 C 权上比较，六色相对差小于 \(10^{-15}\)。这张表包含于 [新增 696 对](../results/v20rv_manswer.json)，两张表不可相加。
- [运行器](../src/v20rv_mrun.py) 在 \((n,r,N)=(18,0.024,100),(24,0.014,134)\) 两个复圆上投影 Laurent 系数，结果取 acb 中点。两轮最大 \(|\Delta|/(1+|\mathrm{ref}|)\) 约 \(1.30\times10^{-10}\)，位于 \(z=0.01\)。这是内部稳定性检验，未给严格尾界。单个颜色在分组内仍有极点，不能将有限系数解读为可测量的总谱。

在项目根目录执行以下命令。运行器复用各自目录中的已存在圆点。若公式改变，请给运行器另选结果目录。
 
~~~powershell
$env:PYTHONPATH="$PWD\build\lib;$PWD\src"
$env:OPENBLAS_NUM_THREADS='1'
python tests/v20rv_test.py
python src/v20rv_table.py
python src/v20rv_run.py 2
python src/v20rv_mrun.py 2
python src/v20rv_check.py
python src/v20rv_tcheck.py
~~~

