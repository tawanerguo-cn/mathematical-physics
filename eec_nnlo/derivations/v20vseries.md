# 三体的精确小角展开和全部 Laurent 系数

对 Born 归一化的开角 \(dz\) 密度，取 \(b=-\epsilon\)。[VV](v20vv.md)、[两项三体补偿](v20vvrest.md) \(A_R,A_V\) 和 [匹配后的 \(H_3\)](v20hard.md) 均有
\[
 V_{\lambda,c}(z)=\sum_{n=-1}^{\infty}z^n\sum_{j=0}^{4}\log^j z
  \sum_{\nu=0}^{3}v_{\lambda c n j\nu} Z_\nu,\qquad
 Z=(1,\zeta_2,\zeta_3,\zeta_2^2).
\]
\(\lambda\in[-4,0]\) 表示 b 的整数幂。色序为 FFF、FFA、FAA、FFf、FAf、Fff、S。所有 \(v_{\lambda c n j\nu}\in\mathbb Q\)。对 \(0<z<1\) 级数绝对收敛。不含端点分布。下面从移动极点直接得到系数，完全不用角度样本确定任何常数。

[VV 数表](../results/v20vseries_exact.json.gz) 和 [其余三层](../results/v20vseries_match_exact.json.gz) 给出 \(-1\le n\le192\) 的所有精确有理数，另含加速坐标 \(x=z/(1+\sqrt{1-z})^2\) 的同阶系数，此分支以 \(\log(4x)/2\) 为对数。更高阶可独立生成。以 \(b^0F^3 z^{-1}\) 为例，按 \(\log^j z\) 升幂排成四个常数的系数矩阵，得到
\[
 \begin{pmatrix}
 2956079/864&-123661/96&-6745/8&-7377/80\\
 -648853/864&1001/4&186&0\\
 2287/32&-165/8&0&0\\
 -31/9&0&0&0\\
 1/16&0&0&0
 \end{pmatrix}.
\]
单态所有 \(z^{-1}\) 项为零。负四阶极点的 \(z^{-1}\) 行为 \((3/2,3/2,3/8,0,0,0,0)\)。

## 一　固定字母和切向边界

令 \(u=\sqrt x,\ L=\log(2u)\)。沿用 [端点矩的移动极点公式](v20vv_moments.md) 中的 \(\Phi_i(T),K_{a,i}\) 和 \(\mathcal D_{ij}\)。五个留数以 \(0,1,-1,i,-i\) 为序写成 \((c,d,e,f,g)\)，每条边都有 \(d=e\)。改取实字母
\[
 \omega=\left(\frac{du}u,\frac{u\,du}{1-u^2},\frac{u\,du}{1+u^2},\frac{du}{1+u^2}\right).
\]
边系数恰为 \((c,-d-e,f+g,i(f-g))\)。记 \(J_{aw}'(u)=\omega_a J_w/du,\ J_\emptyset=1\)。纯零词 \(J_{0^n}=L^n/n!\)，其它非空词的原点切向常数为零。

[边界程序](../src/v20vseries_half.py) 先取 \(u\to0\) 的 \(u^0L^0\) 项，继而取 \(t\to0\) 的 \(t^0\log^0t\) 项。对 qqg 若 Y 在第三槽，先将 \(t\) 反射，改用 \(1-t\) 接近零。此处三条硬边按层次为
\[
 s_0\sim4u^2t(1-t),\qquad s_1\sim t,\qquad s_2=1-t
\]
（反射时交换后两槽）。\(T\to1/2\)，有限的 t 字母只剩 0 和 1。算符的普通对数全无双重切向常数。负比值上的多对数用实反演，趋于零时常数为零，趋于负无穷时权一至四的常数依次为 \(0,-\zeta_2,0,-7\zeta_4/4\)。三胶子基中的 \(D_{01}\) 留 \(\zeta_2\)，其它两个 D 留零。

对 qqg 纯函数 \(G(h;Z)G(g;Y)\)，g 的原字母按编号为 \(0,1,1-Z,-Z\)。所有端点 GPL 取对数切向常数。
* \(Y=s_0\) 时，Y 小于其余非零字母的尺度，只有空 g 留下。Z 取零或一的正则化值。
* \(Y=s_1,Z=s_0\) 时，令 \(v=t'/Z\)，t' 为 G 的内部路径坐标。只余 0 和 \(-1\)，上界趋于无穷。再置 \(y=v/(1+v)\)，两条微分变成 \(e_0-e_1,-e_1\)，其中 \(e_a=dy/(y-a)\)。此时 \(\log(1-y)\) 的双重切向常数为零，因而在一取正规值。h 只留空词。
* \(Y=s_1,Z=s_2\) 时，以 \(1-Z\) 缩放，只余 0 和 1。缩放后上界 \(Y/(1-Z)\) 趋于一，其补量为 \(s_0/(1-Z)\)，对数的双重切向常数为零。h 也取一的正规值。

这些变换产生的切向尺度幂只含 \(\log t\) 和 \(L\) 的正次幂，在所取常数中消失。G 的额外微分 \(d\log(1+Z)\) 只在 [原全角解验证过的行空间](v20vv.md) 消失。这里在该投影内使用删去此边的连接，未假设每个单独的 GPL 也满足它。

由 t 联络中有限字母 \(A_0,A_1\) 把这些初值推到 \(1/2\)，反射时交换字母。设所得 t 解为 \(\sum_w G(w;t)c_w\)，则 \(K_{1,i}\) 的切向常数为 \(\sum_w G(1,w;1/2)c_w\)。若用反射变量则改成 \(\sum_w [G(0,w;1/2)-G(0,w;1)]c_w\)，因为旧 \(dt/(t-1)\) 变成 \(ds/s\)，路径为 \(1\to1/2\)。其余 \(K_{a,i}\) 的原点常数全为零，分母随 \(u\to0\) 发散，积分内的对数增长不改变此结论。

记 \(H_w=G(w;1/2)\)，\(\sigma\) 为交换 0、1 并反转词序。用路径拼接公式
\[
 {\rm Reg}\,G(w;1)=\sum_{w=pq}(-1)^{|p|}H_{\sigma(p)}H_q .
\]
右边按 shuffle 展开，左边先用 shuffle 去首 1 尾 0，再用 MZV 对偶和权五以内恒等式。权四用 \(\zeta(3,1)=\zeta_4/4,\ \zeta(2,2)=3\zeta_4/4,\ \zeta_4=2\zeta_2^2/5\)。权五用
\[
 \big(\zeta(4,1),\zeta(3,2),\zeta(2,3)\big)
 = \big(2\zeta_5-\zeta_2\zeta_3,\;
 3\zeta_2\zeta_3-11\zeta_5/2,\;
 9\zeta_5/2-2\zeta_2\zeta_3\big).
\]
把这些关系和乘任意余权半角词的关系一起做有理消元。权五仍留 12 个形式坐标，允许独立的半角常数存在。全色投影后按每个固定字母词分别合并有理前因子，所有残余半角坐标、\(\zeta_5,\zeta_2\zeta_3\) 都严格为零。因此只需开头的四元基。没有用 PSLQ。

## 二　生成任意阶

[固定字母生成器](../src/v20vseries_build.py) 把 [普通 GPL 系数](../results/v20vv_gpl.json.gz) 清成公共分母 \(u^{10}(1-u^2)^8(1+u^2)^2\)。沿联络逐层降权，遇到原点常数就将当前前缀写入结果。字母 3 每出现一次多乘 i，最后按实部合并。[VV 词表](../results/v20vseries_words.json.gz) 共 566 个不同的词和 3454 项。每个词的有理分子奇偶性等于词中字母 3 的个数，故分子乘 \(J_w\) 只含 \(u\) 偶次幂。

对 \(J_{aw}=\sum y_{mk}u^m L^k\)，四条微分在 \(u\partial_u\) 下相应乘子为
\[
 1,\quad u^2/(1-u^2),\quad u^2/(1+u^2),\quad u/(1+u^2).
\]
把乘子乘 \(J_w\) 的 \(u^mL^k\) 系数记为 \(r_{mk}\)，则
\[
 y_{0,k+1}=r_{0k}/(k+1),\qquad
 y_{mk}=\{r_{mk}-(k+1)y_{m,k+1}\}/m\quad(m>0).
\]
由短词到长词，每阶按 k 降序。取到 \(m=2(N+5)\) 即足够。分子最初的 \(x^0,\ldots,x^3\) 全部严格为零。除回公共分母后写 \(V=x^{-1}\sum_k A_k(x)L^k\)。由 \(z=4x/(1+x)^2,\ L=\log z/2+\log(1+x)\)，有
\[
 [z^n\log^j z]V=
 \frac{4^{-n}}{2^j}[x^{n+1}](1-x)(1+x)^{2n-1}
 \sum_{k\ge j}{k\choose j}\log^{k-j}(1+x)A_k(x).
\]
它对 \(n=-1\) 亦成立，直接把系数留数代换成 x 的留数即可。[代码](../src/v20vseries.py) 用截断幂级数反演生成整表，以上留数式留作单项验证。

## 三　误差界和复算

对每个词定义 \(M_{w,k}\) 为所有 \(m\) 上 \(|y_{mk}|\) 的上界，空词取 1。上列乘子在 m 阶至多累加 m 个低权系数，除以 m 后得到
\[
 M_{aw,k}=\max\!\left(\boldsymbol1_{a=0,k>0}M_{w,k-1}/k,\ M_{w,k}+(k+1)M_{aw,k+1}\right).
\]
首项在 k 为零时直接置零。固定目标 \(z_*>0\) 的 \(\log z_*\)，只让幂级数自变量走 \(|z|=R\)，\(z_*<R<1\)。\(x(z)\) 的幂级数非负，故 \(|x(z)|\le x(R)=r<1\)，
\(|L|\le|\log z_*|/2-\log(1-r)\)。每个词的绝对值由 \(\sum_k M_{w,k}|L|^k/(1-\sqrt r)\) 控制，乘对应多项式系数绝对值和。\(z^5 V\) 的外因子为 \(4^5(1+x)^{-20}(1-z)^{-4}\)，其中 \(|1/(1+x)|\le(1+\sqrt{1+R})/2\)。合并得界 B，则 N 阶以后余项不超过
\[
 B\,\frac{(z_*/R)^{N+6}}{z_*^5(1-z_*/R)}.
\]
在 x 分支直接固定 \(L=\log(4x_*)/2\)，并用 \((1-R)^{-6}(1-R^2)^{-2}\) 控制外因子。以上界由 Arb 连同舍入区间一起求值。[检验表](../results/v20vseries_checks.json) 记录中点 192 阶 z 展开的最大尾界 \(3.38\times10^{-35}\)，与直接 GPL 最大绝对偏差 \(3.80\times10^{-54}\)。改用 x，64 阶尾界为 \(1.53\times10^{-29}\)。两个角 \(0.37,0.5\) 在两种坐标各三档共 420 个区间均与直接 GPL 重叠。还用 [对数和二对数解](../results/v20hardpole_exact.json) 按有理多项式核对了前两极的全部 194 阶，用留数式核对 1160 个有理系数。

[三体匹配版](../src/v20vseries_match.py) 将算符子基嵌入上述连接，逐条核对微分边。分别从 \(A_R,A_V,H_3\) 自己的 GPL 系数求出 [实字母词表](../results/v20vseries_match_words.json.gz)，结果满足 \(VV+A_R+A_V-H_3=0\)。按 3454 个有理多项式项分别为零，且在 z、x 两个坐标中所有生成的有限系数也分别为零。[匹配核验](../results/v20vseries_match_checks.json) 在半角与三套原 GPL 的比较中，192 阶 z 展开最大绝对偏差 \(2.79\times10^{-54}\) 以内。该恒等式使用同一减除方案，不能用它独立确定有限的 \(H_4,H_5\)。

接口 layer 选 VV、rr3、rv3 或 H3，其中 rr3、rv3 是原局域表的两种补偿，H3 只在 \(b^0\) 行非零。解释器返回四元基上的有理数。iterate 产出的每项已乘角度幂和全部对数，按七色排列。使用 sum_row 可避免在低工作精度下逐项累加。[四体 UV 级数](v20vseries_uv.md) 亦可沿相同接口逐阶计算。

~~~python
import v20vseries_match as m
c = m.coefficient('VV', -1, b_power=0, color='FFF')  # 5 logs x 4 constants
b = m.enclose('H3', '0.5', 96, 'x')
for n, term in m.iterate('rr3', '0.5', -2, nmax=12):
    print(n, term)
s = m.sum_row('rv3', '0.5', 0, nmax=192)
~~~

整表存储格式为每条记录 \([b,c,k,j,d,A]\)，即 \(v_{bcnkj}=A[n+1]/d\)，未出现的项为零。直接读取无需重新生成。复算命令如下。

~~~powershell
$env:PYTHONPATH="$PWD\build\lib;$PWD\src"
$env:OPENBLAS_NUM_THREADS=1
python src/v20vseries_build.py
python src/v20vseries.py
python tests/v20vseries_check.py
python src/v20vseries_match.py
python tests/v20vseries_match_check.py
~~~
