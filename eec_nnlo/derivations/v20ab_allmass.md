# FFf 的 PP 与 PG 测量中两类转移项的全质量解析解

[五体角积分](v20ab.md)第 3 节将初级两腿测量化为球面有限部、共线对数和软天线项。这里把后两项连同测量能量和虚度全积掉。两项都给出可逐项求值的级数，对每个固定的开区间角度都有几何尾界。它们依赖有限部的分拆约定。加入整色时必须在原积分中同时删掉这两项和对应的零质量减项。

## 1 分拆与有限部

沿用 \(W=zxy,\ m=1-x-y+W,\ r=1-u/m,\ r_m=1-u/(1-x)\)，记 \(e=1-z,\ Z=zm/(e+zm)\)。下标 0 表示 \(r=0,\ m=u,\ y_0=(1-x-u)/(1-zx)\)。令
\[
 B_0=\frac{(xy_0)^2G_{\rm Born}}{24(1-zx)},\quad
 \ell=\ln(W_0uZ_0),\qquad D=\frac{x^2y^2m}{48(1-r)(1-zx)}.
\]
令 \(C_{\rm PP}, C_{\rm PG}\) 仅含单位角变量的球面有限部，剔除 \(J\ln\Lambda\)。把软减项上限延至 1，即令真实发射在 \(r_m<r<1\) 为零，便有
\[
\begin{split}
 uD_{\rm PP}&=\mathcal R_{\rm sph}(u)+\mathcal S(u)+\mathcal C(u),\\
 \mathcal R_{\rm sph}&=\int_0^{1-u}dx\left\{\int_0^{r_m}\frac{dr}{r}
 [D r^2(C_{\rm PP}+2C_{\rm PG})-4B_0\ln Z_0]+4B_0\ln Z_0\ln r_m\right\},\\
 \mathcal S&=\int_0^{1-u}dx\, B_0[\ell^2+2\operatorname{Li}_2(1-Z_0)-6+6\ln W_0-4\ln^2 W_0],\\
 \mathcal C&=\int_0^{1-u}dx\, B_0\,\Xi .
\end{split}
\]
\(\Xi\) 在第 3 节给出。延长积分补回的 \(4B_0(\ell\ln r_m+\ln^2r_m)\) 恰好等于原天线中显含上限的项。PP 在等式左端始终包括 PG 的两个排序。

对 \(F=\mathcal S,\mathcal C\)，记
\[
 \int_0^1u^{\nu-1}F(u)\,du=\sum_{j=-3}^0 f_j\nu^j+O(\nu),\qquad
 P_F(L)=f_{-1}-f_{-2}L+\tfrac12 f_{-3}L^2.
\]
由于 \(\int_0^1u^{\nu-1}\ln^j u\,du=(-1)^j j!/\nu^{j+1}\)，所求常数为 \(f_0=\int_0^1[F(u)-P_F(\ln u)]du/u\)。这里只对固定正质量已相消的结果再取 Mellin 矩。

## 2 软天线的七个光滑函数

省略下标 0，作 \(u\mapsto y\)。Born 迹与一条分式恒等式为
\[
 G_{\rm Born}=8xy\left[\frac{e}{(1-x)^2}+\frac{e}{(1-y)^2}
 +\frac{2z(1+m)}{(1-x)(1-y)}\right],\quad
 \frac1{(1-x)(1-y)}=\frac{e}{e+m}\left(\frac1{1-x}+\frac1{1-y}+\frac ze\right).
\]
用 \(x,y\) 交换对称性，得到
\[
 S(\nu)=\frac13\int dxdy\,(xy)^3m^{\nu-1}\left[\frac{2e}{(1-x)^2}+
 \frac{4ze g}{1-x}+2z^2g\right]\Psi,\qquad g=\frac{1+m}{e+m}.
\]
域为 \(0<x<1,\ 0<y<(1-x)/(1-zx)\)。写
\[
\begin{gathered}
 L=\ln m,\ P=\ln W,\ D_0=\ln z-\ln(e+zm),\ G_1=\ln[(e+zm)/e],\\
 F=\operatorname{Li}_2(e/(e+zm))-G_1 L,\quad F(0)=\zeta_2,\quad
 F'=\frac{zD_0}{e+zm}-\frac{G_1}{m},\\
 \Psi=A+B L+C P+4LP+4L^2-3P^2,\qquad
 A=D_0^2-6+2F,\ B=4D_0+2G_1,\ C=6+2D_0 .
\end{gathered}
\]
只有 \(A,B,C,gA,gB,gC,g\) 需要在 m 上展开。其余积分统一为
\[
 K_p(\sigma,j)=\int dxdy\frac{(xy)^3m^{\sigma-1}W^j}{(1-x)^p}
 =z^j\frac{\Gamma(a)^2\Gamma(\sigma)\Gamma(a+\sigma-p)}
 {\Gamma(2a+\sigma-p)\Gamma(a+\sigma)}
 {}_2F_1(a,a;2a+\sigma-p;z),\qquad a=4+j .
\]
令 \(y=(1-x)t/(1-zx)\)，先作 t 的 Beta 积分，再作 x 的 Euler 积分即得此式。每个 \(m^i L^bP^c\) 对应 \(\partial_\nu^b\partial_j^c K_p(i+\nu,j)|_{j=0}\)。[Mellin 程序](../src/v20ab_mellin.py) 由 \(j/\nu=0,1,-1,2\) 的幂级数恢复 \(\nu K_p\) 三次以内的二元 Taylor 系数。若 \(F_c={}_2F_1(a,a;c;z)\)，则用相邻关系
\[
 c(1-c)(1-z)F_{c-1}+c[c-1-(2c-2a-1)z]F_c+z(c-a)^2 F_{c+1}=0 .
\]
小 z 从高 c 向下递推，大 z 由 \(1-z\) 处的连接式计算 \(c=2a+\nu\) 的初值及导数，消去显式的两项 \(\Gamma(\pm\nu)\) 极点后向上递推。两个 Gauss 种子都只在 \(z_*\le1/2\) 求和。若 \(|\nu|\le1/8,\ |a|\le H,\ \Re c>0\)，第 n 项起的比值上界可取 \(z_*(1+H/n)^2\)。程序用该几何级数及其一次矩控制余项，再用 Cauchy 界传递至各个系数。

[软项程序](../src/v20ab_softall.py) 在 \(m_k=(1-\cos(k\pi/N))/2\) 作 Lobatto 插值。离散余弦变换后以 \(T_k(1-2m)={}_2F_1(-k,k;1/2;m)\) 转为整数系数的多项式。取
\[
 d=3e/4,\qquad \rho=1+2d+2\sqrt{d(1+d)},\quad L_*=\ln(4/e)+\pi/2 .
\]
相应的 Bernstein 椭圆上 \(\Re m\ge-d,\ |m|\le1+d\)。于是可用
\[
 |D_0|\le D_*=-\ln z+L_*,\quad |G_1|\le2L_*,
 \quad |F|\le\zeta_2+(1+d)\tfrac4e(D_*+1),\quad |g|\le4(2+d)/e .
\]
第三个界来自沿直线积分 \(F'\) 并写 \(G_1/m=\int_0^1 z/(e+zmv)\,dv\)。对任一光滑因子 h，用这些式子代入得到 \(M_h\)。余弦系数界、混叠到次数不超过 k 以及 \(\max|T'_k|=k^2\) 给出
\[
 |h(m)-I_N h(m)|\le 8m M_h\sum_{k>N} k^2\rho^{-k}.
\]
这里关键是插值在 \(m=0\) 精确，故额外得到因子 m，全部负次系数保持不变。有限部的绝对尾界由
\[
 \int\frac{(xy)^3|\ln m|^b|\ln W|^c}{(1-x)^p}dxdy
 \le 2^{b+c} b!c!\ K_p(1/2,-1/2)
\]
相乘求和得到。程序的 major 返回此界，Arb 球另行包住有限和中的计算误差。

## 3 共线对数的劈裂积分

考虑 \(v=0\) 处的 \(p_c\parallel p_b\)。合并后能量 \(Y=y+rm/(1-zx)=(1-u-x)/(1-zx)\)。夸克带能量分数 w，则 PP 的被测能量为 \(wY\)，PG 为 \((1-w)Y\)。把第 3 节角留数乘上 \(Dr^2dr/r\) 并换成 \(dw\)，对应两项为 \(B_0w P(w)\) 和 \(B_0(1-w)P(w)\)，其中 \(P(w)=(1+w^2)/(1-w)\)。PP 的另一共线端点利用 \(x,y\) 交换等价，PG 原有两个排序。

令 \(b=(1-x-u)/u,\ d=\ln b,\ l=\ln(W_0u)\)。两项中的 \(\ln\Lambda\) 为
\[
 l+2d+\ln w+2\ln(1-w)-
 \begin{cases}
 \ln[1+b(1-w)] &{\rm PP},\\
 \ln(1+bw) &{\rm PG}.
 \end{cases}
\]
共同截断 \(r>\epsilon\) 给 PP 的 \(1-w>\eta=\epsilon/[b(1-\epsilon)]\)。PG 在对应的软端可积。直接计算
\[
\begin{split}
 \int_0^{1-\eta}P(w)[l+2d+\ln w+2\ln(1-w)]dw
 &=-2(l+2d)\ln\eta-2\ln^2\eta-\tfrac32(l+2d)+19/4-2\zeta_2+o(1),\\
 \int_0^1(2/t-3+3t)\ln(1+bt)dt&=-2\operatorname{Li}_2(-b)-3J(b),\\
 J(b)&=\frac{(1+b)^2}{2b^2}\ln(1+b)-\tfrac34-\frac1{2b}.
\end{split}
\]
第二行是按同一对数合并两个测量后的结果。乘上 2 并减去 \(4\int_\epsilon^1\ln(W_0 u r^2)dr/r\)，得到
\[
 \boxed{\Xi=4ld+4d^2-3l-6d+\tfrac{19}2-4\zeta_2+4\operatorname{Li}_2(-b)+6J(b).}
\]

## 4 共线项的两个外积分

令 \(v=(1-x)/(1-zx), H=(1-zv)^{-1},\ \mu=1-x=e vH,\ t=y_0/v,\ u=\mu(1-t),\ k=1-vt\)。两变量均为单位区间，质量矩为
\[
 C(\nu)=\int dvdt\frac{(1-v)^3 t^3 H^2}{3e}
 \left[v+\frac{e^2 v^3 H^2}{k^2}+\frac{2zv^2H(1+\mu(1-t))}{k}\right]
 \mu^\nu(1-t)^{\nu-1}\Xi.
\]
这里重新记 \(L=\ln t,\ M=\ln(1-t),\ \ell_0=\ln(ze)+\ln(1-v)+2\ln v-2\ln(1-zv)\)，则
\[
 \Xi=\ell_0(4L-4M-3)+8L^2-8LM-2M^2-9L+3M+8-4\zeta_2-4\operatorname{Li}_2(t)-3M/t^2-3/t.
\]

对 \(f=(1,L,M,L^2,LM,M^2,\operatorname{Li}_2(t))\) 分别计算 \(J_f=v\int_0^1 f/k\,dt\)。令 \(P=-\ln(1-v),\ H_{011}=\int_0^v P(s)^2/(2s)\,ds,\ U=\operatorname{Li}_3(v)+H_{011}, H_{101}=P\operatorname{Li}_2(v)-2H_{011}\)，下列多对数的自变量均为 v。
\[
 J_f=(P,-\operatorname{Li}_2,-\operatorname{Li}_2-P^2/2,2\operatorname{Li}_3,
 U+\operatorname{Li}_3+H_{101}-\zeta_2P,\ 2(U+H_{101}+P^3/6),\ \zeta_2P-U).
\]
验证可将 \(1/k\) 展开，逐项与 Beta 函数导数给出的矩 \(m_j=\int_0^1 t^{j-1}f(t)dt\) 比较。以 \(h_j=\sum_{i\le j}1/i,\ h_j^{(2)}=\sum_{i\le j}1/i^2\)，有
\[
 j m_j=(1,-1/j,-h_j,2/j^2,h_j/j-\zeta_2+h_j^{(2)},h_j^2+h_j^{(2)},\zeta_2-h_j/j).
\]
记 \(F_{p,n}=\int t^n f/k^p\,dt,\ I_{p,n}=\int t^n f(1-t)^{\nu-1}/k^p\,dt\)。所需的全部 t 积分可由
\[
 \begin{split}
 F_{1,n}&=\frac{J_f-\sum_{j=1}^n m_jv^j}{v^{n+1}},\qquad F_{2,n}=(1+v\partial_v)F_{1,n},\\
 I_{p,n}&=\frac{I_{p-1,n}-vF_{p,n}}{1-v}+O(\nu),\qquad I_{0,n}=I_{0,0}-\sum_{j=1}^n m_j+O(\nu),\\
 I_{0,0}&=(1/\nu,-\zeta_2,-1/\nu^2,2\zeta_3,\zeta_3,2/\nu^3,\zeta_2/\nu-2\zeta_3)+O(\nu)
 \end{split}
\]
生成。这里用 \(k=(1-v)+v(1-t)\)。先乘回 \((1-v)^3\)，所得有限项在 v 端点可积。余下的 \(O(\nu)\) 在乘回该因子后也可逐项估计，用 \(k\ge1-v\) 和 \(t=1\) 已消去的单极作支配。最后乘回 \(\mu^\nu\) 并保留常数项。

余下仅有字母 \(0,1,1/z\) 的超对数。为避免接近端点时的慢收敛，取 \(q=1/(1+\sqrt e)\)，用两个互反区间 \(w=v\in[0,q]\) 及 \(w=x=(1-v)/(1-zv)\in[0,q]\)。后者满足
\[
 d\ln v=(z/(1-zw)-1/(1-w))dw,\qquad P=\ln(1-zw)-\ln e-\ln w .
\]
因此从 \(w=0\) 的边值 \(\zeta_2,\zeta_3,\zeta_3\) 依次积分得到 \(\operatorname{Li}_2,\operatorname{Li}_3,H_{011}\)。两个区间都只需幂级数乘至多三次的显式 \(\ln w\)。[共线项程序](../src/v20ab_coll.py) 的 L.primitive 与 L.integral 使用逐项分部积分，最后一步同样没有数值求积。

为给两个区间共用的尾界，取 \(R=(1+q)/2\)，采用次乘性范数 \(\|\sum a_{ij}w^i\ln^j w\|=\sum|a_{ij}|R^i\)。令 \(B=1/(1-R),K=2-\ln e-\ln z+3\ln B\)，则
\[
 \|v\|,\|1-v\|,\|\mu\|\le2,\quad \|H\|\le 2/e+B,\quad
 \|P\|,\|\ln\mu\|,\|\ell_0\|\le K.
\]
积分对对数次数 \(0,1,2\) 的放大因子依次不超过 \(1,2,5\)，由单项式原函数直接得到。对 \(v^{-n-1}\)，第一段先消去精确为零的前 \(n+1\) 项，第二段用 \(\|1/v\|\le2B\)。程序的 bound 将上述范数逐项代入，给出两段各自每一个 Laurent 系数的被积函数范数上界 M。利用 \(\int_0^1|\ln w|^j\,dw=j!\)，截断至 N 次后的总绝对误差不超过
\[
 12 M(q/R)^{N+1}.
\]
对任意固定 \(z<1\) 都有 \(q<R<1\)。该结论不宣称在 \(z\to1\) 一致。

## 5 拼回原整色和独立核对

令 \(\mathcal B_*=\int_0^1 B_0(x,0)dx\)。由两项在 \(u=0\) 的显式极限相加，三阶极和二阶极应为
\[
 s_{-3}+c_{-3}=4\mathcal B_*,\qquad
 s_{-2}+c_{-2}=-4\ln[z/(1-z)]\,\mathcal B_* .
\]
例如 \(z=1/2\) 时二阶极严格为零。默认九角的 [S](../results/v20ab_softall.json) 与 [C](../results/v20ab_coll.json) 中 laurent 依次记录 \(-3,-2,-1,0\) 次的有限和，tail 为截断余项，value 已合并两类误差。\(z=1/2\) 的两个有限部为
\[
 -5.548573064238005675141,\qquad 8.0271175137415499550007 .
\]
其和为 \(2.478544449503544279860\)，合并球半径小于 \(5.3\times10^{-22}\)。[软项独立检查](../tests/v20ab_softall_check.py) 和 [共线项独立检查](../tests/v20ab_coll_check.py) 直接在未展开的 Born 相空间中抽去端点对数再求积。九角比较的最大 \(|\Delta|/(1+|f|)\) 分别低于 \(4\times10^{-11}\) 与 \(2\times10^{-11}\)。后者另从原角留数出发，在三个不同的正质量点核对了 \(\Xi\)，最大绝对差 \(1.1\times10^{-9}\)。

[拼接程序](../src/v20ab_transfer.py) 将原 [R 积分](v20ab_finite.md) 的 PP 项改为 \(\mathcal R_{\rm sph}\)，质量减项改为 \(P-P_\mathcal S-P_\mathcal C\)，再加上这里算出的 \(s_0+c_0\)。[重组结果](../results/v20ab_transfer.json) 在 \(z=1/2\) 得 \(-6.91142086\)，与原 L2 差 \(-0.00147\)。\(z=0.99\) 得 \(38306.05\)，与原 L2 差 \(0.52\)。这项对照复用了原 PS 和其余部分，改算了球面余项，两种重组的差只作数值诊断。上述几何尾界限于 \(\mathcal S,\mathcal C\)，剩余球面、混合测量及其他含数值积分的项不能沿用此精度。

在项目目录按次序用 Python 运行 src/v20ab_softall.py、src/v20ab_coll.py、tests/v20ab_softall_check.py、tests/v20ab_coll_check.py、src/v20ab_transfer.py 即可复现。最后一项需要原 L2 结果和五体球面动态库。前四项只需将 build/lib 与 src 加入 PYTHONPATH。
