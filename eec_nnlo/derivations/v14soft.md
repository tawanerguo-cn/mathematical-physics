# 宽角双软面与软旁观的第二个能量尺度

沿用[约定](conventions.md)、[双软裸树](v9soft.md)、[再软色边](v11col.md)和[单面原像](v13lift.md)，五体按 \(\sum_{S_5}/12\)。只讨论非单态。令 \(F=C_F,N=C_A,f=T_F n_f,h=1+b,b=-\epsilon\)。下文的测试函数取在三硬体上。先求固定方向的局部系数，未对整个方向空间积分。

## 同阶软能量

三条硬腿边为 \(H_{ij}\)，和为 1。给软腿 0、1 各一个能量为 1/2 的无质量参考矢量，与硬腿的两倍标积为 \(A_i,B_i\)，二者互为 \(W\)。令
\[
 u_i=rA_i,\quad v_i=B_i,\quad U_i=u_i+v_i,\quad w=rW.
\]
把两条软腿的能量分别乘 \(tr,t\)，再把所有边除以 \(1+t(1+r)+t^2w\)。故 \(s_{0i}\sim tu_i,s_{1i}\sim tv_i,s_{01}\sim t^2 w\)。先固定 \(r>0\)，方向远离共线、退化及下述支撑墙。三硬胶子位置为 g，硬夸克边 \(c=2F-N\)，其余边 \(c=N\)。对每个 g 及硬边 \(d=(i,j)\)，定义
\[
 P_d=FT_g c_d/3,\qquad E_d(z)=H_{ij}/(z_i z_j).
\]
\(T_g\) 为 v9soft 第一式。\(t^4 RR\) 的主部直接用该页方框内的 \(u,v,w\) 取上述值。本节给出应从它减去的 \(t^4 S_1\) 主部，均对 g 和 d 求和。

**软硬合并，硬旁观。** 设合并的软腿及剩余软腿的边列为 \((e,z)=(u,v),(v,u)\)。软腿和 l 合并，以硬腿 k 旁观。此时 \(y\sim te_l/H_{lk}\)，映射后 \(\alpha\sim t\min z\)。只有分母 \(H_{lk}/[t(e_l+e_k)]\) 提供主部，补偿及无迹项均次领。由 v11col 再软公式，硬色边变为 \(c_{lk}-N{\bf1}_{\{l,k\}=d}\)。因此此组为
\[
 \frac{P_d}2\sum_{e,z} E_d(z)
 \sum_{l\ne k}{\bf1}_{e_l<H_{lk}\min z}
 (c_{lk}-N{\bf1}_{\{l,k\}=d})\frac{H_{lk}}{e_l(e_l+e_k)} .
\]
系数来自四体 24 个标号中固定 g 和固定软腿后有 4 个标号（夸克交换、胶子交换），乘再软 \(FT_g/2\) 及原像的 2。若旁观为另一软腿，y 有非零极限，映射后仍有软腿，故固定比时无支撑。两条硬腿合并同样被排除。

**两条软腿合并。** 对每个硬旁观 k 置
\[
 D=w/U_k,\quad V_i=U_i-DH_{ki},\quad m=\min_i V_i,\quad
 x=u_k/U_k,\quad X=x(1-x),\quad \rho=D/m .
\]
这里 \(H_{kk}=0\)。映射给 \(y\sim tD,\ H\sim tU_k,\ \alpha\sim tm\)，故仅在 \(D<m\) 保留。母腿必须为软胶子才有主部。再软公式在母腿和 k 之间给 \(N{\bf1}_{k\in d}\)，故标量部分为
\[
 \frac{P_d}{2w}E_d(V){\bf1}_{k\in d}
 \left[Np_g(x,0)+fp_f(x,0)+N{\cal B}_g+f{\cal B}_f\right].
\]
在四维 \(p_g=1/X-2+X,p_f=1-2X\)，
\[
 {\cal B}_a=2\rho(1-\rho)\left[
 c_a(\ln^2(tm)+\zeta_2)-d_a(0)\ln(t^2mU_k)\right],
\quad(c_g,c_f)=(1,0),\quad (d_g(0),d_f(0))=(-11/6,2/3).
\]
即使两条软腿之间夹角不小，仍可出现 \(\ln^2t\)。此处的 \(d_g\) 是不带分数权的正规矩。

**固定方位。** 另加
\[
 \frac{P_d}{3w}(f-hN/2)
 \left[\frac{2X}{h} E_d(V)-
 \left(\frac{a_i}{V_i}-\frac{a_j}{V_j}\right)^2\right],
 \qquad a_i=\frac{u_i-xV_i-(1-x)DH_{ki}}{\sqrt w}.
\]
这里不限制 \(k\in d\)。此式可由 v9soft 的 \(K_d,L_d\) 反推。先令软对相互共线，平方差 \((u_i/U_i-u_j/U_j)^2/w\) 主部即横向差平方，系数分别为 \(-1,h\)。其余项在共线留数仅含点积分数和硬边。再以 v13spin 的映射横向坐标延拓差平方，协方差缩并给 \(2XE_d(V)/h\)，三种旁观平均给 1/3。四维直接检验采用完整迹 Hessian，无需指定胶子极化参考轴。所有非零 b 的张量项仅给因子化推导，未做全维迹的数值逐项比较。

## 补偿的径向积分

固定 r 及方向，将上述齐次式延拓到 \(0<t<1\)。剥去与 t 无关的相空间常数和 \(r^{2b-1}dr\) 后，四维核取 \(t^4r^2\) 加权，径向为 \(t^{4b-1}dt\)。不含补偿的各项按全维核乘 \(1/(4b)\)。记 \(c=c_a,d=d_a(b)\) 为 [v13double](v13double.md) 的正规矩，\(K=(1+b)(2+b)\rho(1-\rho)/\mathrm B(h,h)\)。补偿必须先取全维主部
\[
 {\cal B}_a=K(tm)^{-b}
 \left[\frac{c}{b^2}+\frac{d(tU_k)^{-b}}b-
 (2c/b+d)\frac{(tm)^b}b+
 \frac{c\pi (tm)^{2b}}{b\sin\pi b}\right].
\]
逐幂积分即
\[
 b^3\int_0^1 t^{4b-1}{\cal B}_a\,dt=
 K m^{-b}\left[\frac c3+\frac{bd\,U_k^{-b}}2-
 \frac{(2c+bd)m^b}4+\frac{c\pi b m^{2b}}{5\sin\pi b}\right].
\]
方括号在 \(b=0\) 为 \(c/30\)。此三极来自延拓的补偿项，不能解释成物理极点。直接对三种正 b 下的原式求积见[结果](../results/v14softradial.json)，乘 \(b^3\) 后最大绝对差低于 \(5.78\,10^{-26}\)，比较固定相同输入。最初把 \(c/3\) 作 Python 整数相除，仅得双精度，已改任意精度除法。

## 强排序的转折层

以下取 \(b=0,\ r=\eta t\)，\(\eta>0\) 固定。令 \(R=t^4r^2(RR-S_1)\)，省略公共三体测量。设
\[
 a_i'=A_i/B_i,\quad
 {\cal L}_d=\frac{H_{ij}}W\left(\frac1{A_iB_j}+\frac1{A_jB_i}\right)-E_d(A)E_d(B).
\]
先展开固定比公式。所有 0 与硬腿的硬旁观和所有 01 项均进入。零阶上硬色边的 \(-N\) 与 01 中的 \(1/X\) 重组出 \(N{\cal L}_d/2\)，故无常数。一次项中 \(E_d(V)=E_d(B)[1-r(a_i'+a_j'-W E_d(B))]+O(r^2)\) 对 \(k\in d\) 成立，\(p_g=1/(ra_k')+O(r)\)。费米对项在一次相消，补偿和无迹项从二次开始。用 \({\cal L}_d=E_d(B)(a_i'+a_j'-W E_d(B))/(W a_i'a_j')\) 得系数
\[
 Y=\sum_{g,d}\frac{P_dN}2
 \left[\frac{a_i'+a_j'}2{\cal L}_d-\frac{2E_d(B)}W\right].
\]

还要保留前一节未计入的软旁观。0 与硬腿 k 合并、1 旁观时 \(y\sim rA_k/B_k,\ \alpha\sim t\min B,\ x\sim trW/B_k\)（x 取软腿分数）。此项只在 \(\eta<\eta_k=B_k\min B/A_k\) 进入，软分母给 \(B_k/(rA_k)\)。于是
\[
 \boxed{\lim_{t\to0,\ r=\eta t}\frac{R}{t}
 =\eta Y+\sum_k{\bf1}_{\eta>\eta_k} M_k,\qquad
 M_k=\sum_{g,d\ni k}\frac{P_d N}2 E_d(B)\frac{B_k}{A_k^2}.}
\]
正号表示本应由单软相消的反项被切掉。可先在所有 0 的单软项上取消支撑限制，固定 t 后 \(R(0,t)=0\) 由单软恒等式保证。对固定方向，提取 \(r^2t^4\) 后树的剩余分母在原点非零（软硬和为 \(t(B_i+rA_i+trW)\) 等），支撑内的标量核同理。软旁观的补偿为 \(O(tr\ln^2t)\) 或更小，固定 \(\eta\) 上不能改变一次项。再移除无支撑的软旁观就得到上式。墙上需保留真实映射。被切掉的项在小 r 区按 \(dr/r\) 积分给 \(t\sum M_k\ln(1/t)+O(t)\)，本身径向可积，此估计不覆盖共线方向。仅 FFA、FAA 有此转折项。

## 复算和限制

[程序](../src/v14soft.py) 的五体真值直接从 120 标号、映射四体色树及 Hessian 计算，三种测试同 v13spin。计算软分母用 \(x+(1-x)y\)，直接计算 \(1-(1-x)(1-y)\) 在 \(r=.09t,t=10^{-6}\) 时仅 FFF 的 \(R/t\) 就偏离零约 148，改写后误差回到 \(10^{-3}\) 以内。先排除 \(y\ge1/6\) 避免无支撑映射舍入到 1。

[数据](../results/v14soft.json) 含五个固定比分支，01 合并的旁观数覆盖 0 至 3。按 \(1+|\text{预测}|+\max_{\rm 色}|RR_{\rm 主部}|\) 缩放，\(t=10^{-9}\) 各项最大偏差低于 \(6.40\,10^{-8}\)，减后低于 \(1.04\,10^{-7}\)。四条强排序射线 \(\eta=.03,.05,.15,.5\) 穿过三条分界，\(t=10^{-8}\) 时 \(R/t\) 按 \(1+|\text{预测}|\) 缩放最大偏差低于 \(8.18\,10^{-4}\)。均为局部检验。尚缺比值和方向的全域积分、共线交面与实虚重组。

~~~bash
export PYTHONPATH="$PWD/build/lib:$PWD/src" OPENBLAS_NUM_THREADS=1
python src/v14soft.py && python src/v14softradial.py && python tests/v14soft_test.py
~~~
