# FAf 中主夸克与胶子的 PG 探测

只计 \(R\) 中一条主夸克或主反夸克与胶子被探测到的贡献。用 \((s_{Q\bar Q}/H_R)^\nu\) 作次级对调节，\(\nu\) 的 Laurent 系数从负幂保留至常数。以下公式在 \(0<z<1\) 上成立。球面与次级费米子角平均已化为初等函数。最后三重积分保留成定域扇区内的 Chebyshev 矩和。

## 带标号的球面投影

记两条被探测的腿能量为 \(x_a,x_g\)。定义
\[
 W=zx_a x_g,\quad A=x_a-W,\quad B=x_g-W,\quad
 m=1-x_a-x_g+W,\quad h=1-r,\quad s=mh.
\]
余系统中 \(Q\bar Q\) 的动量为 \(K\)。在其与未测主费米子构成的静止系中，
\[
 x=s_{a\bar a}=rA X,\qquad y=2p_g\cdot K=B(1-rY),
 \qquad Z=\frac{mW}{AB}=\frac{zm}{1-z+zm}.
\]
\(X,Y\) 是球上同一随机方向相对两根轴的半正矢，两轴夹角的半正矢为 \(Z\)。以 \(\langle\cdot\rangle\) 表示归一球平均。已含两种主腿标号的密度为
\[
 \mathrm d x_a\,\mathrm d x_g\,\mathrm d r\,
    (x_a x_g)^2 m r\,s^\nu
 \left\langle \frac{N(x,y)}
 {D\,L_1 L_2^2}\right\rangle,\quad
 D=m W (B+m)^2 s(B-y)(y+s)^2 y^4,
\]
\[
 L_1=A+s-x,\qquad L_2=L_1+W+y.
\]
[原核](../src/v20na_proj.py) 的 PG 投影在合并相同幂次后有 6595 个单项式。上式中的重数 2 抵消测量的 \(1/2\)。胶子已被探测，其软极点被能量权抑制。

依次以 \(x-a,x-c,x-c\) 除分子，其中 \(a=A+s,c=a+W+y\)。
\[
 N=R+(x-a)\{H+(x-c)[J+(x-c)Q]\}.
\]
由此得到
\[
 \frac N{L_1L_2^2}=
 -Q+\frac{R}{(W+y)^2 L_1}
 +\frac{J-R/(W+y)^2}{L_2}
 -\frac{H+R/(W+y)}{L_2^2}.
\]
第一项先在固定 \(y\) 的圆上积分。令
\[
 P=rBmW+(AB-2mW)(B-y),\quad T=mW(AB-mW)(rB-B+y)(B-y).
\]
有
\[
 B^{2n}\langle x^n\mid y\rangle=
 \sum_{j=0}^{\lfloor n/2\rfloor}\binom n{2j}\binom{2j}{j}P^{n-2j}T^j.
\]
[精确分式约化](../src/v20napg.py) 再以 \(y=B,0,-s,-W\) 展开主部和多项式，共 31 项。约分后系数的分母只含 \(B,m,W,h,B+m,B+W\) 及有理数。引入 \(W+y\) 的过程中表面上可能出现的 \(W-s\) 已完全抵消。
## 31 个积分的统一求值

任意仿射球面形式 \(L=\mu+\vec v\cdot\hat n\) 定义 \(d=\mu^2-|\vec v|^2\)。对第二个形式 \(M=\beta+\vec w\cdot\hat n\) 定义 \(e=\beta^2-|\vec w|^2,\ C=\mu\beta-\vec v\cdot\vec w\)。基本函数为
\[
 \Phi(u)=\frac{\log(1+\sqrt{1-u})-\tfrac12\log u}{\sqrt{1-u}}.
\]
单分母由 \(\langle L^{-1}\rangle=\Phi(d/\mu^2)/\mu\) 及 \(\langle L^{-2}\rangle=1/d\) 给出。对两个分母先合并参数，再把 \(\langle L^{-2}\rangle\) 代入即可得
\[
 \left\langle\frac1{LM}\right\rangle
 =\int_0^1\frac{d\xi}{\xi^2d+2\xi(1-\xi)C+(1-\xi)^2e}
 =\frac1C\Phi(de/C^2).
\]
代码使用 \(L=L_1,L_2\)，\(M=y+v\)，其中 \(v=0,s,W\)。记 \(\beta_0=B(1+h)/2\)，有
\[
 \begin{aligned}
 \mu_1&=(A+s+h(A+m))/2,\qquad \mu_2=\mu_1+W+\beta_0,\\
 d_1&=h(A+m)(A+s),\qquad
 d_2=h[h+r(A+B+W)]+rW,\\
 e&=(B+v)(hB+v),\\
 C_1&=\tfrac12[B\{h(A+m)+h(A+s)\}+r^2mW]+\mu_1 v,\\
 C_2&=C_1+h B^2+W\beta_0+(\mu_2-\mu_1)v.
 \end{aligned}
\]
\(d_2\) 已用 \(A+B+m+W=1\)。保持空间向量不动，作 \(\mu\mapsto\mu-p,\beta\mapsto\beta-q\)，取 \(p^{i-1}q^{j-1}\) 正是 \(\langle L^{-i}M^{-j}\rangle\)。所需最大 \(i=2,j=4\)。含一个正次幂的分子满足
\[
 \left\langle\frac yL\right\rangle=
 \beta_0\left\langle\frac1L\right\rangle+
 \frac{\vec v\cdot\vec w}{|\vec v|^2}\left(1-\mu\left\langle\frac1L\right\rangle\right).
\]
对于 \(M=y-B\)，单分母的共同发散系数在 31 项中代数为零。用 \(L_*=L|_{y=B}\)，取
\[
 \left\langle\frac1{y-B}\right\rangle_{\rm FP}=0,\qquad
 \left\langle\frac1{L(y-B)}\right\rangle_{\rm FP}
 =-\frac1{rB L_*}\log\frac{L_*^2}{d}.
\]
这相当于把 \((rB L_*)^{-1}\log \epsilon\) 从 \(Y>\epsilon\) 的积分扣掉。[球面程序](../src/v20napg.cpp) 以
\(2(1-u)\Phi'(u)=\Phi(u)-1/u\) 递推导数，\(u\) 靠近 1 时用
\(\sum_{n\ge0}(1-u)^n/(2n+1)\)。[独立测试](../tests/v20napg_test.py) 核对分式分解、\(y=B\) 残数抵消，并对原投影直接做 72 阶双角积分。四组点 [最大缩放差](../results/v20napg_check.json) 小于 \(1.9\,10^{-14}\)。
## 正扇区及 Laurent 系数

令 \(\alpha=\sqrt{1-z}/(1+\sqrt{1-z}), U=\alpha I\)，
\(X_0=U/(1-z+zU), Y_0=1-U\)。取两半区
\[
 (x_a,x_g)=(tX_0,tY_0),\quad(tY_0,tX_0).
\]
每半区的能量雅可比为 \(\alpha t(1-zX_0Y_0)/(1-z+zU)\)，
\(m=(1-t)(1-ztX_0Y_0)\)。对 \(t,h\) 分别用 \(v/(1+v)\) 或 \(1/(1+v)\)，每个 \(v\) 都在 \((0,1)\)。[扇区生成器](../src/v20napg_fan.py) 将三个正变量 \(I,T,H\) 作单项式代换
\((I,T,H)_j=\prod_i\eta_i^{M_{ij}}\)。
对 \(d_i/\mu_i^2,(hB+v)/(B+v),d_i e/C_i^2\) 的分子和分母逐项比较权重，直到每项都有一致主单项式。得到 26 个扇区，逐原始立方体核实
\(\sum_M|\det M|/\prod_i\sum_j M_{ij}=1\)。

将 \(s=\eta^\gamma \hat s\) 写成单项式乘光滑因子，\(\Phi\) 的显式对数系数为 \(-1/(2\sqrt{1-u})\)，按同样的有理幂次递推其导数。每个变量用 [一维 Mellin 矩](../src/v20ab_fastmom.py)
\[
 \int_0^1 q^{j+\gamma\nu-1}(\log q)^k\,dq=
 \frac{(-1)^k k!}{(j+\gamma\nu)^{k+1}},\qquad k=0,1
\]
做解析延拓。无 \(\nu\) 调节的轴按 \(j\ge1\) 处理。对余下的光滑部分取 Chebyshev 插值，张量积收缩。代码另用
\(\eta=q/[\lambda+(1-\lambda)q]\) 改变取样分布，Jacobian 与 \(\log(\eta/q)\) 均并入光滑部分。
[求和器](../src/v20napg_sum.py) 提供三种算术，默认软件 binary128 计算 31 个角矩，也可用 long double，或在 \(h,W\) 较小及 \(W,m\) 同时偏小时加精。三种都用 float64 取能量节点并作末层矩收缩。
## 半角值

执行 `python src/v20napg_sum.py --mixed 29 34 39` 可重算下表。每阶数采用该数量的单轴节点，三轴等阶。参数 \(\lambda\) 按奇偶分别取 1.90 和 1.62。

|节点| \(\nu^{-4}\) | \(\nu^{-3}\) | \(\nu^{-2}\) | \(\nu^{-1}\) | \(\nu^0\) |
|--|--:|--:|--:|--:|--:|
| [29](../results/v20napg_29m.json) | \(1.5\,10^{-15}\) | 2.2677988141592 | −13.7777575658 | 49.2045017899 | −140.775026168 |
| [34](../results/v20napg_34m.json) | \(−3.2\,10^{-16}\) | 2.2677988141592 | −13.7777575711 | 49.2045018103 | −140.775026088 |
| [39](../results/v20napg_39m.json) | \(−4.3\,10^{-15}\) | 2.2677988141594 | −13.7777575728 | 49.2045018171 | −140.775026060 |

最后两组常数相差 \(2.9\times10^{-8}\)。该差值反映改变量化精度和节点后的数值稳定性，未给出严格的余项上界。这里仅给 PG 行，需要与其它探测标号及软投影合并后才能比较物理谱。
