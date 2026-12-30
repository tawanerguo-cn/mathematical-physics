# \(C\) 参数一阶矩中的 \(C_F^2C_A\) 三胶子实发射

本文计算
\[
 M_{5,3g}^{FFA}=6\int_0^1 z(1-z)\,H_{5,3g}^{FFA}(z)\,dz .
\]
归一为 Born 截面，\(a_s=\alpha_s(Q)/(2\pi)\) 的三次项，剥去 \(C_F^2C_A\)。这里的 \(H_5\) 沿用[混合色的指数软减除](v20mix.md)和[四维角反项](v20mixcounter.md)。它包括五体匹配中的低粒子数积分。同味干涉、匹配后的 \(H_3,H_4\) 另算。

## 在测量前积分角变量

令旋量列为 \(a=(\sqrt{A},0), b=(0,\sqrt B), g=(\sqrt{u_g},\sqrt{v_g}e^{i\phi_g})\)。把两行模方和各取为 1。记
\(e_{ij}=\langle ij\rangle, s_{ij}=|e_{ij}|^2,\ E_i=\sum_j s_{ij}, D=\sum_{i<j}s_{ij}\)。
则 \(x_i=E_i/D,\ z_{ij}=Ds_{ij}/(E_i E_j)\)。先积去测量中的 \(\delta\) 函数得到
\[
 C=3\sum_{i<j}\frac{s_{ij}}D(1-z_{ij})
   =3\sum_{i<j}\frac{s_{ij}}D
         \frac{\left|\sum_k e_{ik}\overline{e}_{jk}\right|^2}{E_iE_j}.
\]
第二式用 Plücker 恒等式，避免背对背处两项相减。各粒子数都使用这个权，最终计算没有角窗。

固定逆序对 \(i,j\)，记另一胶子为 \(\gamma\)。这里沿用[圆盘图](v20mixreal.md)，取
\[
 \alpha=u_i+u_j,\qquad \beta=v_i+v_j,\qquad
 u_\gamma=r(1-\alpha),\quad v_\gamma=s(1-\beta).
\]
故 \(A=(1-r)(1-\alpha),\ B=(1-s)(1-\beta)\)。

再令
\[
 \begin{gathered}
 \chi=\sqrt d\,e^{i\psi},\quad w=\left(\frac{1+\chi}{1-\chi}\right)^2,\quad
 \omega=|w|,\quad \phi_i=\arg w,\quad \phi_j=0,\quad \phi_\gamma=\phi_i+\phi,\\
 p=\frac{u_i}{\alpha}=\frac1{1+l},\quad
 v=\frac{v_i}{\beta}=\frac{\omega^2}{l+\omega^2},\qquad
 t=\frac{s_{ij}}{\alpha\beta}
 =\frac{l|1-w|^2}{(1+l)(l+\omega^2)} .
 \end{gathered}
\]
将两条带色腿互换，限制 \(0<l<1\)，补回因子 2。全测度为
\(d\ln\alpha\,d\ln\beta\,d\ln l\,d\ln d\,d\ln r\,d\ln s\,d\phi\,d\psi/(2\pi)^2\)，实轴均在单位区间。
以[相干流](../src/v20mixspin.hpp)的 \(N=(AB)^2\rho_\gamma\sqrt{\rho_i\rho_j}s_{ij}\,\mathcal M_5\) 表示迹，其中 \(\rho_k=u_k v_k\)。令
\[
 F=\frac{2NC}{AB D^3},\quad
 W=\frac{16}{|1-\chi^2|^2}
 \left[\frac{\omega}{(1+l)(l+\omega^2)}\right]^2,\quad
 q=\frac{(1-\alpha)(1-\beta)W}{D^3}.
\]
被积函数为 \(F(r s\alpha^2\beta^2l^2d q)^\nu\)。\(N\) 含固定逆序对的色权、螺旋求和及胶子阶乘，无需额外乘 3。

## 先除去两类单面

定义 \(Q(y)=1-y+y^2/2,\ I=\nu^{-1}-(1+\nu)^{-1}+[2(2+\nu)]^{-1}\)。

在 \(r=0\) 或 \(s=0\) 时取夸克分裂核，分别有 \(F(0,s)=Q(s)F(0,0)\)、\(F(r,0)=Q(r)F(0,0)\)，且 \(q\) 在这两个面上都等于 \(q(0,0)\)。故将光子共线项成对减去，留下
\[
 \mathcal F_\nu=F q^\nu-Q(r)Q(s)F|_{r=s=0}\left(q|_{r=s=0}\right)^\nu .
\]
其余显幂在差外。解析补回
\[
 R_{\rm AP}=2I^2 G_A[(T_{ij}H)^\nu],\quad H=s_{ab}/D,
 \quad T_{ij}=\sqrt{\rho_i\rho_j}s_{ij}/D^2.
\]
\(G_A\) 和下文的 \(G_F\) 取四体树级带 \(C\) 测量的矩，均含 \(1/2!\)。

以 \(\Delta_u f=f-f|_{u=0}\) 定义差，法向显幂不随之替换。对于调节量按 \(u^{b\nu}\) 缩放的单面，有
\[
 \int d\ln u\,u^{b\nu} f(u)
  =\frac{f(0)}{b\nu}+\int d\ln u\,u^{b\nu}\Delta_u f .
\]
按[圆盘端面法](v20mixface.md)把 \(d=0\) 与 \(l=0\) 合并，剩余必须同时含 \(\Delta_l\Delta_d\)。记
\[
 \begin{aligned}
 g_i&=e^{i\gamma_E\nu}\Gamma(1+i\nu)\qquad (i\ \text{在此表示实数下标}),\\
 M(\nu)&=2\left(2\nu16^\nu \int_0^1 x^{2\nu}(1-x)^{2\nu-1}(1-x+x^2)^2\,dx
 +\frac{g_{1/2}g_1g_{-3/2}}{g_{-1/2}g_{-1}g_{3/2}}-16^\nu\right).
 \end{aligned}
\]

这里 \(G_F^\ast=G_F[(\rho_\gamma\rho_{P_g}^2/D^3)^\nu]\) 取胶子两种标号的平均，\(P_g=i+j\)。\(\mathcal L_C\) 是硬三体带 \(C\) 的树级矩，\(\rho_g\) 在 \(\mathcal L_C\) 内以硬质量平方为单位。两面之和为
\[
 R_{\rm disk}=\frac{M(\nu)}{\nu^2}
       \left\{G_F^\ast-I^2\mathcal L_C[(\rho_g^2H)^\nu]\right\}.
\]
第一项来自合并 \(ij\)，第二项是把光子投影也合并 \(ij\)。后者中夸克端的尺度因子 \(H^\nu\) 不能忽略。

## 两条三共线面的整体投影

记 \(\alpha=0\) 面上 \(\sigma=s(1-\beta),\ Y=\beta/(1-\sigma)\)。于是
\(d\ln s\,d\ln\beta=d\ln\sigma\,d\ln Y\)，体积取正。硬三体的质量平方 \(D_h=1-r\sigma\)，三条边为
\[
 H=(1-r)(1-\sigma)/D_h,\quad A_h=(1-r)\sigma/D_h,\quad
 B_h=r(1-\sigma)/D_h,\quad \rho_g=A_h B_h/H.
\]
\(F\) 分解为
\[
 F|_{\alpha=0}=
 \frac{(1-r)(1-\sigma)r\sigma}{D_h^3}\,
 C_3\frac{2H+A_h^2+B_h^2}{A_h B_h}\,
 \mathcal P(Y,l,d,\psi).
\]
关于 \(r,\sigma\) 的因子配对数测度正好给 \(\mathcal L_C\)。光子共线投影在这里退化成两体 \(C_2=0\)。\(\beta=0\) 对称。

用 \(d\mu=d\ln l\,d\ln d\,d\psi/(2\pi)\)，定义
\[
 \begin{aligned}
 T_0(\nu)&=\int d\mu\, (l^2d)^\nu\Delta_l\Delta_d[\mathcal P(0)W^\nu],\\
 U(\nu)&=\int d\ln Y\,Y^{2\nu}\int d\mu\,(l^2d)^\nu
            \Delta_l\Delta_d[\mathcal P(Y) W^\nu],\\
 A_c(\nu)&=\mathcal L_C[(\rho_g(1-A_h)^2(1-B_h)^2/H^2)^\nu],\\
 B_c(\nu)&=\mathcal L_C[(\rho_g(1-A_h)^2)^\nu].
 \end{aligned}
\]
在双端点 \(\alpha=\beta=0\) 上，硬三体权是 \((r\sigma/D_h^3)^\nu\)，即 \(A_c\) 的权。在 \(\alpha=0\) 单端点还多出 \((1-\sigma)^{2\nu}\)，即 \(B_c\) 的权。按两个单面和重叠的容斥，得到
\[
 R_{\rm end}=\frac{B_c(\nu)U(\nu)}{\nu}
                -\frac{A_c(\nu)T_0(\nu)}{4\nu^2}.
\]
在连通双软投影 \(\widehat D=\nu^4D_{\rm corr}\) 中，两个光锥行总量的 Laplace 积分恰给 \(g_2^2/(4\nu^2)\)。去除该因子和圆盘端面就有
\[
 T_0(\nu)=\frac{4\widehat D/g_2^2-M(\nu)}{\nu^2},\qquad
 T_0(0)=-\frac{67}9+\frac{\pi^2}3+\frac{44}3\ln2.
\]

令 \(x=1-Y,\ R=x+Yt\)。通过与[单端真实三共线](v20mixtri.md)比较可计算剩下的 \(U\)。在该面上
\(s_{bij}/D=\alpha (1-\sigma)R/D_h\) 到首阶。三共线式把径向积分取到簇质平方等于硬尺度，这要求从 \(U\) 的角积分再乘 \(R^{-2\nu}\)，并正好去掉 \(B_c\) 中的 \((1-A_h)^{2\nu}\)。在 \(l=0\) 或 \(d=0\) 时 \(R=x\)，合并胶子后夸克分裂给 \(Q(Y)\)。由此
\[
 \begin{aligned}
 U(\nu)&=2\nu\mathcal T_q^{NA}(\nu)
   -\frac{M(\nu)}{\nu^3}g_2g_{-2}(1/2-3\nu/4+\nu^2/2)
   +2\nu K+O(\nu^2),\\
 K&=\int d\ln Y\int d\mu\,
                 \Delta_l\Delta_d[\mathcal P(Y)\ln R] .
 \end{aligned}
\]
这里保留的有限项 \(K\) 反映两种径向上界之差。\(Y=0\) 时 \(\ln R=0\)，所以该差没有额外的软边界项。

## 将 \(K\) 化成球面平均与 Euler 和

三共线的原迹分子记作 \(N_c(a,b,c,x,y)\)，见 [177 项多项式](../results/v20mixtri_kernel.json)。定义
\[
 \mathcal N(p,v,t,x)=\frac{-N_c(xp,x(1-p),(1-x)t,x,(1-x)v)}
                         {x(1-x)^4},\qquad
 h=\sqrt{pv(1-p)(1-v)} .
\]
直接换元给出
\(\mathcal P(Y)=\mathcal N/(htR^2)\)，其中 \(t=p+v-2pv-2h\cos\phi_i\)。

先在 \(K\) 中减去 \(Q(Y)\ln x\,\mathcal P(0)\)，解析补回 \((5/8-\zeta_2)T_0(0)\)。该差在 \(l=0\) 为零，\(d=0\) 的自旋相关剩余是零均值的二次谐波。把 \(d\) 改为 \(t\) 时 \(t/d\to 16p(1-p)\)，比例不依赖 \(\psi\)，所以这个谐波在圆周平均后不会产生有限的法向补偿。\(l=0\) 角点先取固定 \(l\) 的圆周平均，再利用软主部已相减取极限。

恢复两个标号后
\[
 d\mu\,\mathcal P(Y)\;\rightsquigarrow\;
 \frac{dp\,dv\,d\phi_i}{2\pi}\frac{\mathcal N(p,v,t,x)}
                                    {2p(1-p)v(1-v)t^2R^2},\qquad 0<p,v<1.
\]
右边 \(t\) 是两个独立球面方向夹角的一半的正弦平方，边际测度为 \(dt\)。记 \(J(x,t)\) 为此密度的条件平均。固定 \(v,t\)，有
\[
 p=v+t-2vt+2\sqrt{vt(1-v)(1-t)}\cos\theta ,
 \quad \langle 1/p\rangle=1/|v-t|,\qquad
 \langle1/(1-p)\rangle=1/|1-v-t|.
\]
先拆 \(\mathcal N/[p(1-p)]\) 为二次多项式和两个单极。分子在 \(p=0,1\) 时分别含 \(v-t,1-v-t\)，恰消掉两处分母，留下符号函数。把 \(v\) 上剩余有理式分段积分得到

\[
 \begin{aligned}
 J(1,t)&=\frac{-11/3-4\ln t+2\ln(1-t)}t,\\
 \frac{J(x,t)-Q(Y)J(1,t)}{1-x}
   &=-\frac{D_0}{6R^2}+\frac{1+x^2}R\ln t,\\
 D_0&=-3Y^3q_t^2+2Y^3q_t+3Y^2q_t^2+2Y^2q_t+7Yq_t-Y-10,\qquad q_t=1-t.
 \end{aligned}
\]
结合得到
\[
 K=(5/8-\zeta_2)T_0(0)+
 \int_0^1 dY\,dt\left[
 \left(-\frac{D_0}{6R^2}+\frac{1+x^2}{R}\ln t\right)\ln R
 +\frac{Q(Y)}Y J(1,t)\ln\frac{R}{x}\right].
\]
两处表面的 \(t^{-1}\) 和 \(Y^{-1}\) 在最后一项由对数差消去。\(x,t\to0\) 时 \(D_0=O(x+t)\)，只剩可积的 \(1/(x+t)\) 乘对数。\(R=1-Yq_t\)，所以可以直接按 \(Yq_t\) 展开。若 \(D_0=\sum d_{ij}Y^iq_t^j,\ 1+x^2=\sum f_iY^i\)，上式三项对应
\[
 \sum_{n\ge1}\left[
 \sum_{ij}\frac{d_{ij}[(n+1)H_n-n]}{6(n+i+1)(n+j+1)}
 +\sum_i\frac{f_i H_n H_{n+1}}{(n+i+1)(n+1)}
 +\sum_i\frac{f_i(2H_n^2-11H_n/3)}{2n(n+i)}
 \right].
\]

第一项须先同 \(n\) 求和，利用 \(\sum_{ij}d_{ij}=0\) 后，整个级数通项为 \(O(\ln^2 n/n^2)\)。对 \(H_n\) 用 \(H_{n-1}=H_n-1/n\) 逐次移位，只需
\(\sum H_n/n^2=2\zeta_3,\ \sum H_n/n^3=5\zeta_4/4,\ \sum H_n^2/n^2=17\zeta_4/4\)。
[符号实现](../src/v20cmmix_s2.py) 对每个和做部分分式，并显式检验三个可能的发散和都消失。得到
\[
 \boxed{K=(5/8-\zeta_2)T_0(0)
     +\frac{17}{12}+\frac{\pi^2}4-\frac{31}{2}\zeta_3+\frac{29\pi^4}{180}
      =-5.18554496486638\ldots}
\]

至此 \(R_{\rm end}\) 的 \(\nu^{-2},\nu^{-1},\nu^0\) 依次为
\(9.7363852113,-54.2674519030,118.4533174086\)。
[边界程序](../src/v20cmmix_endpoint.py) 也用二重积分直接核对三个 Euler 和及不带对数的差，最大绝对差低于 \(2\times10^{-11}\)。[局部比较](../results/v20cmmix_s2_check.json) 中，64 个一般点的原迹多项式与五体自旋极限最大缩放差约 \(1.9\times10^{-15}\)。

这部分推导中只有 \(G_F,G_A,\mathcal L\) 和未投影真树依赖具体的测量。对 \(z=0,1\) 处为零的光滑 EEC 测试函数，使用并腿时的能量加性，仍可直接使用以上 \(M,T_0,U,K\)。这是分布意义的化简，逐点数值还需要处理内部的测量约束。

## 唯一的内部积分及组装

另外可用[有限正交基上的单位圆积分](v20cmmix_phi.md)精确积掉光子方位，将以下内部项减为七维。此式单独检验方位积分。

写 \(\mathscr I\) 为前述 8 维测度上的
\[
 \mathscr I=\int\Delta_\alpha\Delta_\beta\Delta_l\Delta_d\,\mathcal F_0 .
\]
此项没有负次幂，不需要对内部节点求 \(\ln q\)。特别地
\(\mathcal F_0|_{l=0}=\cos\phi_i\,\mathcal F_0|_{l=d=0}\)，其中右端显式余弦取原 \(d\) 处。故两重差可用
\[
 \Delta_l\Delta_d\mathcal F_0=
 \mathcal F_0(l,d)-\mathcal F_0(l,0)+(1-\cos\phi_i)\mathcal F_0(0,0).
\]
程序同时取 \(\phi,\phi+\pi\)，消去光子横动量的一次项。为集中采到 \(\alpha\sim\beta\) 或 \(r\sim s\) 的区域，先在单位变量上使用条件分布
\(G(u)=(1-\epsilon)u+\epsilon(1-a)u/[a+(1-2a)u]\)，反解 \(G(u)=v\) 并乘 \(1/G'(u)\)。第二套坐标又让 \(r,s\) 依赖于 \(l\) 的原始抽样变量，并平滑 \(\psi\) 的两个端点。两套坐标在整个开区间上覆盖，没有按权重剔除或截短样本。真正的法向端点在实现中用 \(10^{-26}\) 近似，逐个样本组的最大节点以长双精度、\(10^{-34}\) 重算。此项的逐点差可积，但没有对剩余尾部给出方差的严格界。

最终
\[
 M_{5,3g}^{FFA}=\mathscr I+
 [\nu^0]\left\{R_{\rm AP}+R_{\rm disk}+R_{\rm end}
          -S-D+O-\mathcal A\right\}.
\]

[低阶投影程序](../src/v20cmmix_counter.py) 逐项使用 [三线软积分](v20mix.md) 与 [完整角反项](v20mixcounter.md)。四体采用 [32 张射影图](../src/v20cmmix_four.py)，每张图的调节幂由六条边的轴次数线性给出，保留 \(G_F,G_A,G_F^\ast\) 到 \(\nu^2\) 和 \(S_g\) 到常数。四体使用 \(10^{-15}\) 作为面值近似，\(S_g\) 由[专用程序](../src/v20cmmix_insert.py)计算。早期 four 文件中的同名占位列未参与任何总值。

三体以 \(H+A_h+B_h=1\) 为坐标，测度为
\(6H(2H+A_h^2+B_h^2)\,dA_h\,dB_h/[(1-H)(1-A_h)(1-B_h)]\)。
对于 \(L_k\) 的普通边幂矩，把乘积逆分母写成两因子逆分母之和的一半即可取闭式。若 \(a+b+c=1\)，则
\[
 \int\frac{a^{p-1}b^{q-1}c^{r-1}}{(1-a)(1-b)}\,da\,db
 = B(p,q+r-1)B(q,r)
 {}_3F_2\!\left(\begin{matrix}1,q+r-1,q\\p+q+r-1,q+r\end{matrix};1\right)
\]
由 \(a=1-u,b=uv\) 得到。程序也对六个排序区直接算了对数矩。两项基准为
\(\mathcal L_C[1]=24\zeta_2-33\)、\(\mathcal L_C[\ln H]=54-48\zeta_3\)。
有限部组装中主要项为

| 项 | 常数 |
|---|---:|
| \(-S-D+O-\mathcal A\) | −30870.862223 |
| \(R_{\rm AP}\) | +30449.078951 |
| \(R_{\rm disk}\) | +300.910964 |
| \(R_{\rm end}\) | +118.453317 |
| 以上之和 | −2.418990 |
| \(\mathscr I\) | +37.734387 |

[完整组装表](../results/v20cmmix_summary.json) 给出
\[
 \boxed{M_{5,3g}^{FFA}=35.3154\quad
 \text{扰动标准误 }0.2641,\qquad
 \text{确定性求积两档之差 }-0.1340.}
\]
标准误只包括独立扰动 Sobol 网格之间的变化。两种正式坐标各用 \(8\times2^{18}\) 个点，分别给 \(34.9054\pm0.4807\) 和 \(35.7254\pm0.2191\)，按等权平均，标准误按方差相加再除以 4 后开方。两中值相差 1.55 个联合标准误。正式网格中单个节点对一份扰动的最大贡献达 1.67，最大节点的长双精度复算差低于 \(1.8\times10^{-11}\)。第三种独立的 \(8\times2^{17}\) 坐标给 \(36.3280\pm0.6438\)，未计入总值。

确定性求积从 \((n_G,n_{S_g},n_K,n_{\rm end})=(11,11,22,30)\) 提至 \((18,15,32,44)\)，四个极点残差的最大绝对值从 \(4.87\times10^{-3}\) 降至 \(3.61\times10^{-5}\)。两档之差不构成误差上界，统计及网格诊断均不能排除未采到的极窄峰。

作为独立检查，[未经角端面降维的计算](../results/v20cmmix_agg_17_245639_1.json) 对四条对数轴展开所有子集，保留光子共线的解析补回与同一低阶反项。八份 \(2^{17}\) 点给 \(40.03\pm8.34\)，其单极与零相差约 2.55 个样本标准误。分项比较中盘端面的单极与解析值偏离 2.63 个样本标准误，三共线层三个系数都在 0.59 个样本标准误以内。此直接检查只验证重排和端面推导，不独立验证共用的低阶匹配。

## 复算

在项目目录令 PYTHONPATH 包含 build/lib 和 src，OPENBLAS_NUM_THREADS 及 OMP_NUM_THREADS 设为 1。需要项目的 Python 依赖和 g++。先以 python 运行下列文件得到下层矩及检查，已有归档时可仅运行最后的汇总和回归。

```powershell
python src/v20cmmix_four.py 11 18
python src/v20cmmix_insert.py 11 15
python src/v20cmmix_counter.py 11 11 22
python src/v20cmmix_counter.py 18 15 32
python src/v20cmmix_s2.py
python src/v20cmmix_endpoint.py
python tests/v20cmmix_s2_check.py
python tests/v20cmmix_local.py
python tests/v20cmmix_moment.py
```

五体程序按重复编号增量写入。下列第二、三条对应正式内部值，第四条是未降维检查。用新种子复算时，汇总脚本也应指向相应批次。

```powershell
python src/v20cmmix_interior.py 17 8 138221 14 1.45 1.45 2.25 1.8 1.45 1.45 1.45 1.45 1.4 1.5 1.25 1.25
python src/v20cmmix_interior.py 18 8 671029 124 1.65 1.65 1.9 1.9 1.65 1.65 1.3 1.3 1.0 1.4 1.65 1.65
python src/v20cmmix_interior.py 18 8 856311 1020 1.72 1.72 2.0 1.9 1.7 1.7 1.5 1.5 1.6 1.55 1.6 1.6
python src/v20cmmix_real.py 17 8 245639 1 2.2
python src/v20cmmix_report.py 17 245639 1
python src/v20cmmix_summary.py
python tests/v20cmmix_summary.py
```
