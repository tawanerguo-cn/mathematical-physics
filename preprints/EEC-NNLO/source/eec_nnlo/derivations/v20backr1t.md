# 背对背裸 RV 的 \(m=1\) 固定圈角端点

[全表](../results/v20backr1t_full.json) 给出 \([s_t^{-1}]H(\chi,b,s_t)/(\chi b)\) 的 \(\chi\) 主部。两端 \(t=0,1\) 已相加，尚未扣除与 \(X,Y\) 面的交集。\(b=-\epsilon\)，已剥去 \(y_{\rm back}^{\,b}\)。字段 terms 的每一行为颜色下标、\(b\) 次数、\(\chi\) 次数、精确系数，颜色顺序 FFF、FFA、FAA、FFf、FAf、Fff、S。覆盖 \(b^{-5}\) 至 \(b^0\)，\(\chi^{-3}\) 至 \(\chi^{-1}\)，省略零项。[最初至双极的表](../results/v20backr1t.json) 使用相同归一化。

## 固定圈与单纯形降阶

[原始圈表](../src/v20kernel.py) 每项为
\[
 w b^j\,\frac{\prod s_{ij}^{a_{ij}}}{\prod_{m\in e}s_m}
 J_L(\alpha^\nu),\qquad
 J_L(P)=\Gamma(L-b)\int_{\Delta_{N-1}}P F^{b-L},\quad
 F=\sum_{i<j}\alpha_i\alpha_j s_{M_i\oplus M_j},\quad
 L=N-2-\tfrac12(n-\textstyle\sum\nu_i).
\]
测量乘子为
\[
 \frac{e^{-3\gamma_E b}\cos(\pi b)}{2(1+b)\Gamma(1+b)^2}
 (1-X)^2(1-Y)^2
 [XY(1-X)^2(1-Y)^2]^{\chi b}
 [t(1-t)]^{s_t}.
\]
掩码定义见 [四体坐标](../src/v20backm1rv_core.py)。取 \(t=0\) 时只 \(s_6,s_9\) 有整体因子 \(t\)，取 \(t=1\) 交换粒子 2、3。先在一般 \(b,\chi\) 下取 \(s_t\) 留数。在光滑因子中可置 \(s_t=0\)。因 \(F=F_0+tF_1\)，取 \([t^{-1}]\) 时第 \(r\) 次圈 Taylor 系数为 \((-1)^r J_{L+r}(P F_1^r)/r!\)，其中 \(J\) 在 \(F_0\) 上。\(F_0=0\) 的项整体携带 \(t^b\)，不在 \(s_t=0\) 上。圈的非普通标度同样带有非零 \(b\) 斜率。

令 \(S_{ij}=s_{M_i\oplus M_j}\)（对角为 0）。若 \(S\lambda=\mathbf1\)，记 \(c=\sum\lambda_i\)，用切向场 \(\lambda_i-c\alpha_i\) 分部积分得
\[
 J_L(P)=J_{L-1}\left(
 \sum_i(\lambda_i-c\alpha_i)\partial_i P+
 c(2L-2-2b-N+1)P\right)+\sum_i\lambda_i J_{L-1}^{\alpha_i=0}(P).
\]
在双方向运动学 \(s_{M_i\oplus M_j}=(u_i-u_j)(v_i-v_j)\)，两组前缀分量分别来自 \(1-X,X\) 和 \(1-Y,Y\)。若四列 \(1,u,v,uv\) 线性无关，可使 \(\lambda\) 仅支撑在四个位置，四矩为 \(0,0,0,1\)，从而 \(c=0\)。[降阶程序](../src/v20backr1t_ibp.py) 对各链逐一验证恒等式。剩余第一类为两个线性因子的乘积，支撑不交，各最多含两个不同的 \(\alpha\)。第二类为三质量三角，可把 \(L\ge2\) 降至 \(L\le1\)。原始 4119 个多项式合并降至 347 个。

第一类先按两组比例分离 Dirichlet 积分。对组内矩 \(\int_0^1t^n(1-t)^m(1-t+zt)^{b-L}dt\) 置 \(v=1-(1-z)t\)，直接展开 \((1-v)^n(v-z)^m\) 并取 \(v=1,z\) 的原函数之差。\(z\) 是 \(X,1-X,Y,1-Y\) 之一，外部两轴各做一次 beta 积分。两类共用圈因子 \(G=\Gamma(1-b)\Gamma(1+b)^2/\Gamma(1+2b)\)。

## 三角的端点和交集

把第二类旋转为 \(x=X\) 或 \(1-X\)，\(y=Y\) 或 \(1-Y\)，
\[
 F=\alpha\gamma+\alpha\beta A+\beta\gamma B,\quad
 A=(1-x)(1-y),\qquad B=xy.
\]
在任一外部端点，可交换 \(x,y\) 或同时反射两轴并交换 \(\alpha,\gamma\)，令所考察的端点为 \(x=0\)。单项为 \(\alpha^i\beta^j\gamma^k\)，令 \(\beta=(1-\alpha)u\)、\(\lambda=L-b\)。分离 \(B^z\) 的 Mellin 核为
\[
 \frac{\Gamma(-z)\Gamma(\lambda+z)
 \Gamma(i+1-\lambda-z)\Gamma(j+k+2-\lambda+z)}
 {\Gamma(i+j+k+3-2\lambda)}
 \int_0^1 \frac{u^{j+z}(1-u)^{k+z}\,du}
 {[1-(y+x(1-y))u]^{\lambda+z}}.
\]
右边两支留数在 \(z=n\) 和 \(z=i+1-L+b+n\)，再对 \(x(1-y)\) 作有限 Taylor。第一支是上节的 beta 矩。第二支的 \(u\) 积分降到 1 和
\[
 K(y)=\frac{b y}{J}\int_0^1\frac{u^b(1-u)^b}{1-yu}\,du,\quad
 J=\frac{\Gamma(1+b)^2}{\Gamma(1+2b)},\qquad
 K'=-\frac{2bK}{y}+\frac{b(1-K)}{1-y}.
\]
在零点 \(K=O(y)\)，在 1 端的非解析支为
\(-\Gamma(1-b)\Gamma(1+2b)(1-y)^b y^{-2b}/\Gamma(1+b)\)。两端递推给出所有交集。积分 \(y^{i+ab}(1-y)^{j+db}K\) 依据上式分部降为 beta 加唯一的 \(i=-1,j=0\) 母矩。其每阶由 \(K_1=-G_1,\ K_{n+1}=(-2G_{0\cdot}+G_{1\cdot})K_n\) 逐字前缀，再与两端对数 shuffle 后取 \(G_{0\cdot}(1)\)。

用 \(P_x\) 表示抽出两端 \(x^{-1+\rho b}\) 项并乘 \(1/(\rho b)\) 的算子，以 \(I_x\) 表示完整积分。三角端点和为 \(P_xI_y+I_xP_y-P_xP_y\)，两种次序给出完全相同的交集。在 \(x\to0,y\to1\)，任意次 \(x\) 导数造成的附加 \((1-y)^{-d}\) 都被 Taylor 因子 \((1-y)^d\) 补掉。以 \(\alpha/\beta,\gamma/\beta\) 作射影坐标时多项式为 \(uv+Au+Bv\)，两个独立阈值为 \(u\sim B,v\sim A\)。扣除两轴端点后可逐阶取 Hadamard 有限部。

## 三角内部

\((I_x-P_x)(I_y-P_y)\) 对 \(\chi\) 在零点正则，乘最外面的 \(1/(\chi b)\) 时仅需它的 \(\chi^0\)，故这一步可把两轴调节幂置零。记
\[
 T_{ij}=J^{-1}\int\alpha^i\gamma^j F^{b-1},\qquad
 L_{ij}=(bJ)^{-1}\int\alpha^i\gamma^j F^b,\quad
 E_{ij}=\frac{(1+b)_i(1+b)_j}{(1+2b)_{i+j+1}}.
\]
置 \(\beta=1-\alpha-\gamma,\ H=1-A-B\)。有
\[
 (i+j+2+2b)L_{ij}=E_{ij}/b+A T_{i+1,j}+B T_{i,j+1}.
\]
再对 \(\alpha^i\gamma^j F^b/(bJ)\) 分别沿两方向分部。以 \(\begin{pmatrix}-2A&H\\H&-2B\end{pmatrix}\) 左乘 \((T_{i+1,j},T_{i,j+1})^T\)，第一分量为
\(E_{ij}/b-\delta_{i0}B^b E_{0j}/b-iL_{i-1,j}-A T_{ij}\)，第二分量由交换 \(i,j\) 和 \(A,B\) 得到。行列式为 \(-(x-y)^2\)。只余 \(E,A^b,B^b\) 和 \(D=(x-y)T_{00}\) 四类。

对标量三角按 \(x\) 微分再用单纯形恒等式降阶，得
\[
 \partial_xD=b\left(\frac1x-\frac1{1-x}-\frac2{x-y}\right)D+
 \frac{1-A^b}{bx}+\frac{1-B^b}{b(1-x)}.
\]
\(D_0=2(\mathrm{Li}_2 x-\mathrm{Li}_2 y)+\ln(xy)\ln((1-x)/(1-y))\)，而 \(D_1\) 在 \(x=0\) 的切向值为
\([b^3]((1-y)^b-1+y^bK(y))\)。在 1 端同时反射两坐标并变号。

对 \(D_1\) 分部后，唯一需要单独定界的母矩为 \(M(y)=\int_0^1 D_1(x,y)/(x-y)\,dx\)。将 \(\partial_y\) 写成 \(\partial_x+\partial_y-\partial_x\) 后混合极点消去。设 \(Q(s)=1/s-1/(1-s)\)，则
\[
 M'(y)=\mathrm{FP}\int_0^1\left[(Q(x)+Q(y))\frac{D_0}{x-y}+
 \frac{\log^2 A}{2xy}-\frac{\log^2 B}{2(1-x)(1-y)}\right]dx
 -\frac{D_1(1,y)}{1-y}-\frac{D_1(0,y)}{y}.
\]
边值为 \(M(0)=-\mathrm{FP}\int_0^1D_1(0,x)\,dx/x\)。对表观极点记 \(H_w(y)=\mathrm{FP}\int_0^1G_w(x)dx/(x-y)\)。有 \(H_\emptyset=\log(1-y)-\log y\)，非空词 \(w=av\) 满足
\[
 H_w'=\frac{H_v-G_w(1)}{y-a}+\frac{G_w(1)}{y-1}.
\]
零端切向值为 \(G_{0w}(1)\)，当 \(w=0^n\) 且 \(n\) 为奇数时另加 \(2\zeta(n+1)\)，来自 \(1/\lambda-\pi\cot(\pi\lambda)y^\lambda\)。高重极点由逐次微分得到。交换积分次序后，三阶 \(-1,0,1\) 的逐色结果完全一致。

## 复现和检验

在项目根目录设置 Python 路径含 build/lib 与 src，限制计算为一线程。依次运行 src 下前缀为 v20backr1t_ 的 raw.py、ibp.py、beta.py、eval.py、triangle.py、join.py、tensor.py、hpl.py、final.py，最后运行 [独立测试](../tests/v20backr1t_checks.py)。

固定 \(b^r\) 阶并剥去 \(1/(\chi b)\)，乘 \(\chi^2(1+\chi)^2(1+2\chi)^2\) 后是次数至多 \(6+r+2\) 的多项式。每个轴的斜率只有 \(\chi,2\chi,\chi+1,2\chi+1\)，外积分前的最低幂为 \(b^{-2}\)。用 \(\chi=2,\ldots,13\) 作有理插值和留出检验。与 [独立 X、Y 面表](../results/v20backm1rv_hardXY.json) 的三重与二重交集截至 \(b^{-1}\) 比较，14 和 26 个非零项逐项相等。

[测试记录](../results/v20backr1t_checks.json) 覆盖七个拓扑的 1,052,239 个原始项，在有理点直接形成 \(F^{5-L}\) 后取两端留数。整表降阶前后在 \(b=5\) 去掉 \(\Gamma(1-b)\) 后独立求 Dirichlet 矩，全色精确相等。另把正单纯形分为六个序区，独立四维高斯求积 \(D_0/(x-y),D_1/(x-y)\) 的六个测试矩。56 阶最大绝对偏差约 \(1.04\times10^{-10}\)。[共线盒部分](v20backr1t_box.md) 使用另一套外部斜率。
