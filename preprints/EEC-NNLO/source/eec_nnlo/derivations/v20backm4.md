# 背对背裸 RV 的 \(m=4\) 单极支

沿用 [Mellin 矩](v20mellin.md) 和 [背对背射线](v20backfan.md) 的记号。令 \(y=1-z,\ \xi=y/z,\ H=z^3E,\ b=-\epsilon,\ h=1+b\)。本页只算 Born 归一的裸 RV，未加入 UV、RR 或接触项。对
\(\int \xi^\nu H\,d\xi,\ \nu=1-\alpha\)，取 \(\nu=-1-n-4b\) 处的留数，得到 \(H\) 的 \(\xi^{n+4b}\) 系数。一般 b 下这支为单极。

## 结果

全色 \(n<0\) 的和恒为零。写 \(G=\cos(\pi b)\mathcal F_4\)，其中
\[
 \mathcal F_4=e^{-3\gamma_Eb}
 \frac{\Gamma(1-b)^2\Gamma(1+3b)^2\Gamma(1-3b)}{\Gamma(1+4b)} .
\]
在 \(n=0\) 时 \(H\) 的 \(\xi^{4b}\) 系数与 \(E\) 的 \(y^{4b}\) 系数相同。除以 \(G\) 后的三个非零系数为
\[
\begin{aligned}
 F^3&:\quad \frac{1+4b-2b^2-12b^3+9b^4}{3b^2(1+b)^4},\\
 F^2A&:\quad \frac{2+8b+3b^2-7b^3+3b^4-9b^5}{3b^4(1+b)^3},\\
 FA^2&:\quad \frac{12+56b+77b^2+31b^3+15b^4+9b^5}{12b^4(1+b)^3}.
\end{aligned}
\]
所以五阶极点为零，四阶和三阶极点依次为 \((0,2/3,1)\) 与 \((0,2/3,5/3)\)。[汇总](../results/v20backm4_sum.json) 保留到有限项。转换变量时逐图应加 \((2+4b)[\xi^{-1+4b}]H\)，先按图计算再求和。

## 射线与测度

[两套扇面配对](../src/v20backm4_chart.py) 对每个原始族检查 \(w=-2,S=8,L\le0\) 的所有轴，逐条找到原始高斯坐标中的 \(w'=1,S'=4\) 轴。下界满足 \(L=2g\)。[行列式检查](../tests/v20backm4.py) 用原高斯多项式核对三个次数 \(\deg(P,Q,C)=(1+2\sigma-\sum\deg u_i,2\sigma-\sum\deg u_i,\sigma)\)，其中 \(\sigma=\min\operatorname{ord}\hat s_{ij}\)。所以按本页的横动量缩放后没有遗漏退化方向。两套计算都以一般 b 的同一留数为准。

对 225 个族共 242 轴，先按全部外边和圈线置换每个原始迹项。保留 [圈动量平移与 Laplacian](../src/v20kernel.py) 的两个方向和完整 b 多项式。用未归一边
\[
 \hat s_{01}=1,\quad \hat s_{0i}=u_i,\quad\hat s_{1i}=v_i,\quad
 p_i=\sqrt{u_iv_i}\,e_i,\quad
 \hat s_{23}=u_2v_3+v_2u_3-2p_2\cdot p_3 .
\]
令 \(W=|p_2+p_3|^2,\Sigma=\sum\hat s_{ij}\)。以 \(2h\) 维单位球平均为 1，公共测度取
\[
 \frac{e^{-3\gamma_Eb}\cos\pi b}{2h\Gamma(h)^2}
 (u_2v_2u_3v_3)^h W^\nu\Sigma^{-4-5b-\nu}
 \prod_{i=2,3}d\log u_i\,d\log v_i .
\]
迹项的外因子为 \(\prod\hat s_{ij}^{S_{ij}}/\prod_{I\in E}\hat s_I\)，E 以重数计，集合用二进制掩码表示。设圈线链 \(N\) 有 l 项，平移幂为 \(\rho\)，Laplacian 层数为 d。令 \(A=l-2-d,\ A_*=A-b,\ F=\sum_{i<j}\beta_i\beta_j\hat s_{N_i\triangle N_j}\)。圈积分在 \(\sum\beta_i=1\) 上为 \(\Gamma(A_*)\int \prod\beta_i^{\rho_i}F^{-A_*}\)。改用一个 \(\beta_c=1\) 的截面时，另乘 \((\sum\beta_i)^{2A_*-l-|\rho|}\)。所有积分先在独立指数收敛域计算，再作亚纯延拓。径向卷积使用
\[
 {\cal R}(t,w)=
 \frac{\Gamma(h)\Gamma(t)\Gamma(h+w)\Gamma(-t-w)}
 {\Gamma(h-t)\Gamma(-w)\Gamma(h+t+w)} .
\]
它是 \(\int D^t|\sqrt a e_2+\sqrt{pD}e_3|^{2w}\,d\log D\) 的角平均除以 \(a^{t+w}p^{-t}\)。

## 193 条软圈轴

令 \((u_2,v_2,u_3,v_3)=(\tau,a,p,\tau D)\)，中心 \(\beta_c=1\)，其余 \(\beta_i=\tau z_i\)。写 \(B=1+a,\ C=1+p,\ R=|\sqrt a e_2+\sqrt{pD}e_3|^2,\ K=a+pD-R\)。则
\[
 W=\tau R,\quad \hat s_{23}=ap+\tau K+\tau^2D,\quad
 \Sigma=BC+\tau(1+D+K)+\tau^2D .
\]
每项的整数阶为 \(l+\sum_{i\ne c}\rho_i-2A+S_{02}+S_{13}-E_5-E_{10}\)，其中 \(E_i\) 表示掩码 i 的重数。到 n 阶只需 [有限 Taylor 展开](../src/v20backm4_soft.py) 至 n 减该整数阶。将 \(F/\tau^2\) 的增量按 \((-\Delta F)^j/j!\) 取出后，把 \(\Gamma\) 和主项的幂移到 \(A'=A_*+j\)。

以 \(N_i\triangle N_c\) 标记 z。每个轴都含 5 与 10，左组在 \(\{1,4,5\}\)，右组在 \(\{2,8,10\}\)。同组内没有非零二次弦，主项是
\[
 z_5+Dz_{10}+\big(\sum_L X_i z_i\big)\big(\sum_R Y_i z_i\big),
 \qquad X=(1,a,B),\quad Y=(1,p,C).
\]
设 Taylor 后 dlog 幂为 \(m_i\)，两组和为 \(P,Q\)，记 \(u=P-A',\ v=Q-A'\)。将两组正变量各自化为总量和单纯形分数。对总量取倒数，剩下两个分数的幂分别增加 v 和 u，得到连同 \(\Gamma(A')\) 的圈积分
\[
 \frac{D^u}{B^vC^u}
 \prod_L X_i^{-m_i}\prod_R Y_i^{-m_i}
 \frac{\Gamma(-u)\Gamma(-v)\Gamma(m_5+v)\Gamma(m_{10}+u)
       \prod_{i\ne5,10}\Gamma(m_i)}
      {\Gamma(P+Q-A')} .
\]
特别地，两个组总量移位给出的 \(B,C\) 均在分母。剩余单项可写成
\(a^{h+i}p^{h+j}D^{t}B^{-X}C^{-Y}R^w\)，其中
\(t\in\mathbb Z+2b,\ w\in\mathbb Z-4b,\ X,Y\in\mathbb Z+2b\)。直接得到
\[
 {\cal R}(t,w)\,
 B(h+i+t+w,X-h-i-t-w)\,B(h+j-t,Y-h-j+t).
\]
全部 Gamma 函数移到 \(1+sb\) 后只剩共同的 \(G/(2h)\) 和有理函数。斜率均非零，取一般 b 时没有隐含的共同面极点。[逐轴被积函数](../tests/v20backm4_softgrade.py) 另以公共分母消去 \(F,H\) 的非整数幂，在独立变量 \(a,p,D,K,z_i,b\) 上精确核验。保守下界 \(-3,-2,-1\) 的数量为 \(8,82,103\)。实际首阶为 \(-1,0,>0\) 的数量为 \(57,64,72\)，与逐轴积分后的首阶完全相同。

## 49 条硬圈轴

取 \((u_2,v_2,u_3,v_3)=(q,a,1/\tau,\tau D)\)。故 \(\Sigma\sim(1+a)/\tau,\ W=|\sqrt{aq}e_2+\sqrt D e_3|^2\)。圈参数在单纯形内不缩放，\(\tau F\) 的首项为 \(F_0\)。掩码 \(9,11\) 的弦质量为 1，\(12,14\) 为 a，\(13,15\) 为 \(1+a\)。给这些掩码次数 \(-1\)，给 10 次数 1，其余为 0，记为 \(\kappa\)。整数阶 \(3+A+\sum\kappa(S-E)\) 均非负。只取零阶后，[精确多项式测试](../tests/v20backm4_integrand.py) 表明 39 条在积分前恒零，另外 10 条均为三角形且 \(F_0=(1+a)\beta_0\beta_2\)。

记
\[
 d_0=E_{10}-S_{13},\quad s=E_7,\quad
 T=1+S_{02}-E_5-d_0,\quad
 L=1+S_{12}+S_{23}-E_6-E_{12}-E_{14}-d_0,\quad
 Y=3+E_{13}+s-T+A-L .
\]
下标为双腿的 \(S\) 指边，E 始终用十进制掩码。若 \(d_0\le0\)，卷积分母有 \(1/\Gamma(d_0)=0\)。若 \(s=0\)，剩余 q 无尺度。其余项的 D、q、\(x=a/(1+a)\) 积分给
\[
 {\cal R}(h-d_0,-1-4b)\,
 B(T-2b,s-T+2b)\,
 B(L-2b,Y+4b).
\]
圈因子为
\[
 \Gamma(A_*)\frac{\Gamma(1+\rho_0-A_*)\Gamma(1+\rho_1)
 \Gamma(1+\rho_2-A_*)}{\Gamma(3+|\rho|-2A_*)}.
\]
[硬圈程序](../src/v20backm4_hard.py) 也保留了零轴的多弦展开。共同 Gamma 因子除去后，10 条的有理和逐色恒零。故它们不会改变前述总系数。

## 复现与独立核验

设置项目的 PYTHONPATH，依次运行 src 下的 v20backm4_chart.py、v20backm4_soft.py、v20backm4_hard.py、v20backm4_sum.py。前两步按族保存检查点。tests 同名前缀下的 v20backm4.py、v20backm4_softgrade.py、v20backm4_integrand.py 分别给出[射线证书](../results/v20backm4_check.json)、[软圈首阶](../results/v20backm4_softgrade.json)、[硬圈消零证书](../results/v20backm4_hardproof.json)。

[独立 Mellin 测试](../tests/v20backm4_mellin.py) 直接对 \(T+xV\) 做源微分，残余正环用单项式变换和 beta 函数计算。原始族 33、54、55、136、137 的 [8 组](../results/v20backm4_mellin.json) 包括两种区域和两个整数阶。逐项比较 Gamma 斜率和有理函数恒等式。这里外因子必须保留
\[
 \frac{e^{-3\gamma_Eb}\cos\pi b\ \Gamma(3+2b)\Gamma(-n-3b)}
 {(1+b)\Gamma(1+b)\Gamma(3-n+b)} .
\]
极轴以 x 作主元时行列式为 2，抵去极点导数的 \(1/2\)。另与五维共面法逐族核对 \(b^{-5}\)。该法先乘 \(\lambda=\delta+b\)，在 \(\delta=-4b\) 处应除以 \(-3\) 才得到此处系数。覆盖范围和逐族比较结果见射线证书。
