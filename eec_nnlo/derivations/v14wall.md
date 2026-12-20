# 穿过退化 Dalitz 区的双面积分

沿用[转换表](conventions.md)及 [v12](v12ang.md) 的 Born、CDR、开角 \(dz\)、全标号除 12、 \(a_s=\alpha_s(Q)/(2\pi)\)、\(u=-\epsilon,\ h=1+u\)。本次计算的精确定义为
\[
 {\cal J}(z,u)=\int dv\,dw_k\,dw_l\sum_{0<D<z}J_D(u)/u^2 .
\]
这里 \(J_D\) 用独立两球的普通自旋平均。把两条角分母分别延拓到整个球上并积分，余下量取双并腿处的值，故每个球给 \((1+2u)/u\)。这是 [v12 第 2 节](v12ang.md) 延拓到所有正能形状得到的一个特定反项。包含碰撞墙趋向 \(T=0\) 同时旁观三角形退化的区域。它与 v13 下端单面留数、不同腿局域扣除有交叠。结果不能直接加到 RR 或拿来独立抵消 VV。

## 用母腿覆盖整张墙

固定匹配 \(0k,1l\)。令母腿 P、Q 分别带测量分数 x、y，第三腿 M。三个不变量依次为 \(H=s_{PQ},J=s_{PM},K=s_{QM}\)，取
\[
 L=1-zt,\quad d=1-z,\quad H=zt(1-t)/L,\quad J=dt/L,\quad K=1-t,
 \quad r=1-x,\quad s=1-y.
\]
\(t=2P\cdot q/Q^2\)。开立方 \(t,r,s\in(0,1)\) 精确映到双面。事实上
\[
 S=rJ+sK+rsH,\quad (1-w_l,1-w_k,1-w_m)=(rJ,sK,rsH)/S,
 \quad v=x(J+sH)/(1-S).
\]
于是 \(T=D=zS/(d+zS)\)。逆变换从 v13 的 a,b,c 求 \(x=a/(a+Sw_k),y=b/(b+Sw_l),H=c/(xy),J=(a/w_k+S)(1-w_l),t=J+H\)。令 \(A=J/(sH),B=K/(rH)\)，则固定 A,B 时 \(S=d(1+A+B)/(zAB)\) 固定。以这两个比值中转，绝对 Jacobian 为
\[
 \frac{d}{L^2}\frac{1+1/A}{1-S}\frac{AB}{rs(1+A+B)^3}.
\]
它乘 \(W(T,0)/(ab w_k w_l)\) 恰好等于 \(xy\,t^2(1-t)^2/(2L^3)\)。用
\(D(1-D)=\prod_i(1-w_i)/(w_kw_l)^2\)，全维幂底化为 \(HJK(xyF)^2\)，其中
\[
 F=S w_k w_l=\frac{rs(J+Hs)(K+Hr)}{Jr+Ks+Hrs}.
\]
关键是保留分母中两个同阶软质量。

令 \(X=r(1-r)\)，定义
\[
 P_q=2+(u-3)X,\quad P_g=2(1-X)^2,\quad P_f=2X-4X^2/h.
\]
用 \(\lambda=2u\) 及
\[
 M_{PQ}=\int_0^1\!\frac{dr}{r}\int_0^1\!\frac{ds}{s}
  P(r)Q(s)[(1-r)(1-s)F]^\lambda,\quad
 N(A;B,C)=\frac{2A+B^2+C^2+u(B+C)^2}{BC}.
\]
六种匹配积分相同，和抵消 v13 留数中的 1/6。记 \(N_H=N(H;J,K)\)，其它循环置换。得到
\[
 {\cal J}=\frac{e^{-3\gamma_Eu}\Gamma(1+u)}{u^2\Gamma(1+2u)^2}
 \int_0^1\frac{t^2(1-t)^2dt}{2L^3}(HJK)^u
 (N_H M_{qq},N_K M_{gq}+N_J M_{qg},0,
 N_K M_{fq}+N_J M_{qf},0,0).
\]
列序 FFF、FFA、FAA、FFf、FAf、S。三个零列只属于此双面。所有幂取正实底。

## 解析积分到双极

记 \(p=P(0)\)，\(d_P(u)=\int_0^1(P(r)-p)dr/r\)，无参数时取零阶。q、g、f 的 \(p\) 为 \(2,2,0\)，\(d_P\) 为 \(-3/2,-11/6,2/3\)，\(d_P'\) 对 u 求导为 \(1/2,0,1/3\)。再定义
\[
 E_P(a)=\int_0^1(P(r,0)-p)\ln[(1-r)(1+ar)]\,dr/r .
\]
以 \(q_0=Q(0)\) 区别于夸克标号，结果是
\[
\begin{aligned}
 M_{PQ}={}&p q_0\left[\frac2{\lambda^2}+\frac{\ln(JK)}{\lambda}
 +\ln J\ln K-3\zeta_2-\operatorname{Li}_2(-H/K)-\operatorname{Li}_2(-H/J)\right]+d_P d_Q\\
 &+q_0[d_P/\lambda+d_P\ln K+E_P(H/K)+d'_P/2]\\
 &+p[d_Q/\lambda+d_Q\ln J+E_Q(H/J)+d'_Q/2]+O(\lambda).
\end{aligned}
\]
推导中把 \(F_0=JKrs/(Jr+Ks)\) 单独积掉。若 \(J\le K\)，按 \(Jr\) 与 \(Ks\) 排序，较小除以较大为 w，则
\[
 \int F_0^\lambda\frac{dr\,ds}{rs}
 =\lambda^{-1}\int_0^1w^{\lambda-1}(1+w)^{-\lambda}
 [J^\lambda+\min(K,J/w)^\lambda]\,dw .
\]
将括号前的 \((1+w)^{-\lambda}\) 换成 1 给
\(J^\lambda[2/\lambda^2+\ln(K/J)/\lambda]\)，差的常数为
\(-2\int_0^1\ln(1+w)dw/w=-\zeta_2\)。另一排序交换 J,K。其余比值中 \(Hrs/(Jr+Ks)\le(z/d)\min(r,s)\)，在常数阶无贡献。两个单变量的对数各给 \(-\zeta_2-\mathrm{Li}_2(-H/K)\) 及其交换式。含 \(P-p\) 的项在 s 端按 \(F/s\to K+Hr\) 积分，其余同理。t 端上硬有理权有界，\(H/J,H/K\le z/d\)，比值排序产生的有限次 \(\ln(J/K)\) 可积。

[级数程序](../src/v14wall.py) 也消掉 t 积分。写 \(P(r,0)-p=\sum c_i r^i\)，\(\rho=zt\)，则
\[
 E_P(H/K)= -\sum_i c_i H_i/i+
 \sum_{n\ge1}\frac{\rho^n}{n}\sum_i c_i[1/i-\mathrm B(i,n+1)] .
\]
\(H_i\) 为调和数。另有 \(-\operatorname{Li}_2(-H/K)=\operatorname{Li}_2(\rho)+\ln^2 L/2\)。对含 \(H/J\) 的函数先用 \(t\mapsto(1-t)/L\) 交换 J,K。余下均为
\[
 \int_0^1 t^{a-1}(1-t)^{b-1}L^{-m}dt=
 \sum_{n\ge0}(m)_nz^n\mathrm B(a+n,b)/n!
\]
及 a,b 和负 m 导数。若另乘 E 或二对数级数，在乘 Beta 前卷积系数。固定开角几何收敛。初测把二阶 m 导数中的 \(\psi_1(m+n)-\psi_1(m)\) 写反，z=.5 时 FFF 双极误得 5.05788，下面的独立算法检出并已修正。最高极 FFF 与 FFA 之和为 \(2A(z)/C_F\)，FFf 三极为 FFA 四极的三分之一。

## 独立分区与常数

[分区程序](../src/v14wall_sector.py) 在整个 t 积分用母腿交换对称，只取 \(s=rw,\ 0<w<1\) 后乘二。自 \(F\) 中抽出 rw 后
\[
 F/(rw)=\frac{(J+Hrw)(K+Hr)}{J+wK+Hrw}.
\]
对余函数 f 直接展开
\[
 \lambda^2\int_0^1 (rw)^\lambda f(r,w)\frac{dr\,dw}{rw}
 =f_{00}+\lambda\int_0^1 t'^{\lambda-1}
 [f(t',0)+f(0,t')-2f_{00}]\,dt'
 +\lambda^2\int_0^1(rw)^\lambda
 [f-f(r,0)-f(0,w)+f_{00}]\frac{dr\,dw}{rw}.
\]
分别保留四、三、二阶，未用上节谐和积分。对 \(t,w\to0\)，有 \(\ln(1+wK/J)\) 的项在差分中按 \(w<t\) 与 \(w>t\) 分开，前者有 \(O(w/t)\) 改善，后者只产生可积的 t 对数。更直接地，取 \(w=t\ell\) 或 \(t=w\ell\)，则
\[
 F=\frac{r\,\ell\,a(1-t)}{L}
 \frac{[d+z(1-t)rw][L+ztr]}{C},\qquad
 (a,C)=\begin{cases}
 (t,d+(1-t)\ell(L+ztr))&w=t\ell,\\
 (w,d\ell+(1-t)(L+ztr))&t=w\ell.
 \end{cases}
\]
两个 C 在闭立方上均至少为 d，后一式 \(dt\,dw/w=dw\,d\ell\)。故原点只有显式单项式幂产生极点。末端 \(1-r,1-rw,1-t\) 只带可积对数。此分解说明先在正 u 积分再作上述 Laurent 延拓合法。

[九角结果](../results/v14wall.json) 使用每个变量两半区各 36、50 个 Gauss 节点，以五次幂聚集到端点。按 \(1+|\text{参考}|\) 缩放，前三个极点与解析级数最大差 \(1.09\,10^{-12}\) 以内，至常数的两网格最大变化 \(1.44\,10^{-8}\) 以内。该变化非严格误差界。另在四点用虚步长检查 Jacobian，将同一墙的两个有序匹配重新配对后，与 v13 独立球的值及一阶导数比对，最大缩放差 \(1.02\,10^{-11}\) 以内。z=.5 时数值如下。

|色列|\(u^{-4}\)|\(u^{-3}\)|\(u^{-2}\)|\(u^{-1}\)|常数|
|---|---:|---:|---:|---:|---:|
|FFF|0.47376445|−3.18547395|4.49718949|33.03297072|−212.341157|
|FFA|6.80339644|−63.0165829|215.901686|112.066332|−5266.39727|
|FFf|0|2.26779881|−17.5409007|−10.6251488|980.365750|

[附加回归](../tests/v14wall_test.py) 在 z=.01,.5,.99 以每半区 13 点固定网格直接计算复 u 的未展开核。每个径向积分用权 \(2u g_i r_i^{2u-1}\)，原点另补一减上述权之和。对 \(u^4{\cal J}\) 在半径 .065 的 28 个单位根方向取离散 Cauchy 系数，至常数与同网格逐项展开最大缩放差 \(1.32\,10^{-11}\) 以内。此检验共享分区和网格，仅验证展开。

仍需积掉同一延拓的单面差及正规两球余项，尤其是 \(k=l\) 的两方向共用旁观腿和旁观三共线。此处单极与常数只给了减后积分及其数值。

~~~bash
export PYTHONPATH="$PWD/build/lib:$PWD/src" OPENBLAS_NUM_THREADS=1
python src/v14wall_run.py
python tests/v14wall_test.py
~~~
