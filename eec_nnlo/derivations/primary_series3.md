# 初级辐射的有序解析级数

## 1. 求和对象和顺序

约定及反项分别见 [统一约定](conventions.md)、[切割匹配](primary_match.md)。此处限 \(0<z<1\)。记 \(b=2/3,\ f=T_F n_f\)。定义有序求和算子
\[
 \mathfrak S_j Q_j=Q_1+\sum_{r=0}^\infty (Q_{2^{r+1}}-Q_{2^r}).
\]
每次先把括号内的实、虚、反项相加。\(N\) 控制 \(K\to q'\bar q'\) 的虚度，\(L\) 控制另一条胶子 g 的未分辨极限，\(J\) 控制其它传播子和标量积分。程序中独立保留传播子阶数 K 和圈积分阶数 R，以下在最内层令 \(K=R=J\)。\(K\) 又用作四动量时写成 \(p_K\)。

\[
 \begin{split}
 \mathcal C_* &= V-2X+\tfrac32 B_f+D_3-\tfrac{10}9(F_0+H_0),\\
 \mathcal P_{NLJ}&=P_{5;NLJ}-P_{4;NLJ}+H_{4;NJJ}
      -\mathrm{KM}_N-b\,h_N(F_0+H_0),\\
 C_{FFf}&=\mathcal C_*+\mathfrak S_N\mathfrak S_L\mathfrak S_J\mathcal P_{NLJ}.
 \end{split}
\]
所有符号均去掉 \(a^3 C_F^2 f\)。\(B_f\) 是 NLO 的 \(C_F f\) 系数，**含 SS**。这里的 H 只含去掉形状因子的一圈有限干涉。分配给 Born 的 \(3/2\) 全部以 \(3B_f/2\) 进入。\(P_5,P_4,H_4\) 同时计 PP、PS、SS，故不可另加旧表的 \(P_{SS}\)。\(h_N\) 是虚度上的减除量，与角分布接触项无关。\(V,X,D_3,F_0,H_0\) 分别见 [V](ab_secondary.md)、[X](ex3.md)、[局域三体](loc3.md)。特别地
\(F_0=2(B_{FF}+2B_X-H_0-3A_0/2)\)。
一般尺度再加 \(-(A_0+4 B_{FF}/3)\ln(\mu^2/Q^2)\)，见 [独立尺度核对](audit3.md)。

上述表达由四维有限切割公式导出。本页和 [收敛分析](primary_convergence3.md) 给出定系数、固定物理解支和有序去调节的论证。这是可逐项生成的解析表示，不是有限长的 GPL 公式。它依赖前两轮 CDR 匹配和常规软、共线因子化，尚无适于给定误差的有效截断指标。实际生成结果仅验证了低阶和各个局部极限。不能用 \(N=L=J\) 同步趋大代替有序和，更不能把第二阶当成物理估计。

## 2. 五体和随动天线

所有 \(s_{ij}\) 以 \(Q^2\) 为单位，腿为 \(a,b',3,4,g\) 即 \(q,\bar q,q',\bar q',g\)。令 \(u=s_{34},\,X_g=s_{15},Y_g=s_{25},\ S_g=s_{12}+X_g+Y_g\)。使用三个多项式
\[
 W_j(t)=1-(1-t)^j,\qquad G_j(t)=\sum_{\ell=0}^{j-1}(1-t)^\ell,\qquad U_N(t)=W_N(t)^6.
\]
\(t G_j=W_j\)，取六次方可使内层极限有简单的一致界。[poly_rr3.py](../src/poly_rr3.py) 读取 [Wick 迹](abrr.md)，收缩完整的 \(p_3-p_4\) 张量。五体核是 \(U_N(u)W_L(X_g)W_L(Y_g)P^2/32\)。先在有理多项式环约掉 \(u^2X_gY_g\) 的公共分母。对同侧自乘出现的 \(X_g^{-2}\) 或 \(Y_g^{-2}\) 作带余除法，余式必须严格为零。其余分母
\[
 (p_i+p_K)^2,\quad (p_i+p_K+p_g)^2,\quad i=1,2
\]
的逆幂逐因子换为 \(G_J\)。这些不变量均不小于 \(u\)。保留 \(X_g,Y_g\) 的绝对量而非除以 \(S_g\)，这样实项是多项式。

用 [primary_sub.md](primary_sub.md) 的映射合并实胶子，保持 \(p_3,p_4\)。在四体事件写 \(S=s_{12}=S_g,\ x=X_g/S,\ y=Y_g/S\)。天线中同样使用 \(W_L(Sx)W_L(Sy)\)，三体辐射相空间中的 S 抵消天线的 \(1/S\)。写 \(w_i=(-1)^{i+1}{L\choose i}\)，\(D_{ijk}=i!j!k!/(i+j+k+2)!\)。方位与 Dalitz 三角的结果为
\[
 I_L(S)=\sum_{i,j=1}^{L}w_iw_j S^{i+j}
 [2D_{i-1,j-1,1}+D_{i+1,j-1,0}+D_{i-1,j+1,0}].
\]
\(P_4\) 核为 \(U_N I_L\mathcal B/16\)，再次将两个初级传播子逐个换为 \(G_J\)。没有任何未完成的天线积分。五体的配对重数按 \(12,15,13,53,34\) 为 \(1,2,4,2,1\)。四体按 \(12,13,34\) 为 \(1,4,1\)。所有核送入 [多项式测量算子](phase_mom3.md)。

## 3. 有质量 K 天线

令 \(U_N(u)=\sum c_j u^j,\ h_N=\sum c_j/j\)，
\[
 \mathrm{KM}_N=b\sum_{j\ge6} c_j \mathcal L[T S^j]M_j,\qquad M_j=\int_0^1 m^{j-1} M(m)\,dm.
\]
这里的 \(S\) 是无质量三体上的 \(s_{12}\)。先取 \(u=m S\) 后积分，所以有 \(S^j\)。将 [有质量树核](primary_match.md) 代入，对 \(\operatorname{Li}_2(-m)\) 分部积分得
\[
 \begin{split}
 W(j)&=\frac2{j^3}+\frac{4(-1)^j}j\left(\sum_{\ell=1}^j\frac{(-1)^{\ell+1}}{\ell^2}-\frac{\pi^2}{12}\right),\\
 M_j&=\frac5j-\frac5{j+2}-\frac3{j^2}-\frac4{(j+1)^2}-\frac3{(j+2)^2}
 +W(j)+2W(j+1)+W(j+2).
 \end{split}
\]
定义
\(E(a,c,d)=\tfrac12(1-z)^c z^d\mathrm B(l,h){}_2F_1(l,l;l+h;z)\)，
\(l=3+c+d,\ h=3+a+d\)。由三体 on-shell 根，
\[
 \mathcal L[TS^j]=E(1,-1,j)+E(-1,1,j)+2E(-1,-1,j+1)
 +2[E(1,j,-1)+E(-1,j,1)+2E(-1,j+1,-1)] .
\]

## 4. 一圈有限干涉的正参数核

[abrr_virt.md](abrr_virt.md) 的规范给出
\(\mathcal H=U_b(12)+U_b(21)+(16+3\ln(u/S))\mathcal B\)。
[poly_v3.py](../src/poly_v3.py) 只读归档中的 virtZQ.f，检查 SHA-256，解析 ub12 函数的 34 个加项。每项为 \(p(s_{ij})u^{-2}A^{-i}B^{-j}\) 乘一个标量核，其中 \(A=s_{134}, B=s_{234}, A+B+S=1+u,\ i+j\le2\)。采用 [Campbell、Glover、Miller，hep-ph/9612413v2](https://arxiv.org/pdf/hep-ph/9612413v2) 第 11–12 页式 (3.1)、(3.4)–(3.6) 及第 21–24 页式 (4.3)、(4.11)–(4.12) 的参数矩和维移关系。此处正号核已把原始环积分的整体号放回系数。可不经维移，直接对下式作单纯形分部积分验证。所有积分都用 \(\prod dx_i\,\delta(1-\sum x_i)\)，非单位归一。
\[
 C_p=\int_{\Delta_2}\frac{p}{Sxy+uyz+xz},\qquad
 J_p(B)=\int_{\Delta_3}\frac{p}{Sxz+Byw+uzw+xw}.
\]
本节 \(z\) 在单纯形内是哑变量。\(C=C_1\) 表示分子为常数 1，\(J=J_1(B)\)。三质量 \(Lc0,Lc1,Lc2,Lc3\) 依次为 \(C,C_z,C_{xz},C_{z^2}\)，对换 \(S,u\) 同时交换 \(x,z\)。一腿无质量的 \(Lc1,Lc2\) 则是 \(\int_0^1dt\,t^{0,1}/[(1-t)a+tb]\)，\((a,b)=(u,A),(B,1)\) 及其交换。第一种盒排列给
\[
 \begin{split}
 Ld0&=(AB-u)J/B-\big[(A+B)/2-u/B\big]C,\qquad Ld1=J-C,\\
 Ld21&=2J_w-C_z,\qquad Ld22=2J_z-C_y,\qquad Ld24=2J_x-C_x.
 \end{split}
\]
另一种盒排列交换 \(A,B\)。该写法没有 Källén 行列式或 \(AB-u\) 的逆幂。物理区内分母正，实支唯一。对三角和盒分母 F，用 \(3 G_J(3F)\) 代替 \(1/F\)。两种 F 都不大于 \(1/3\)，盒的图可把 y 移到 x 后用三角图上界。其它线性分母用 \(G_J\)，\(\ln t\) 用 \(-\sum_{j=1}^J(1-t)^j/j\)。每个参数单项式 \(x^\nu\) 的积分就是 \(\prod\nu_i!/(|\nu|+n-1)!\)，n 为参数个数。最后乘 \(U_N/16\)。

一个实际易错点是有限 J 的标量矩不再满足原先的全部恒等式。先将截断核与 \(3\leftrightarrow4\) 的副本平均，再按重数投影。\(J=2,N=1,z=1/2\) 的 H 混合对由单代表乘四的 \(-0.00058727034413\) 变为 \(-0.00053652713546\)。两者都不是物理 H。对称后测试逐项检查两种交换的多项式差为零。

## 5. 可计算范围

[series3.py](../src/series3.py) 实现了公式，有限指标不自动外推。精确系数在 results/rr3_*.json 和 results/v3_*.json。\(N=L=K=R=2\) 时五体展开有 278658 个有理单项，五种测量分别压缩成 385、394、716、610、384 行。首次把十指标张量一次性转成 Python 字典，在 2.6 GB 进程限制下失败，见 data/rr3_seq.log。改成 80000 项分块，同一系数在约 279 秒内生成，见 data/rr3_retry.log。\(N=2,K=3,R=6\) 的 H 也已投影。直接向高阶推进的中间多项式增长很快。

当前的有限和中含很大的未抵消 \(\ln N\) 等效项。半角第二阶的 \(M_{\rm reg}\simeq2.96812\)，与由实际整色抽样减去 \(\mathcal C_*\) 所需的约 20 相距很远。这里既未声称能据低阶得到物理精度，也没有用抽样修正级数系数。
