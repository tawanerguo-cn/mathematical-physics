# 用真实对子质量排序，积掉全维混合面与盒边界差

采用 [v13 原像](v13lift.md) 的 Born、CDR、\(Q=\mu=1,\ a_s=\alpha_s/(2\pi)\)，\(b=-\epsilon,\ h=1+b,\ k=e^{-\gamma_E b}/\Gamma(1+b),\ F=C_F,N=C_A,f=T_Fn_f\)。这里只算非单态，在五体测量与反项相减时使用光滑测试函数。齐次投影取共同三硬体测量，所以其积分可给出逐开角函数。结果可与 v15 的积分约定衔接。它仍含指定延拓，不是裸 RR 或物理 C。

## 1. 一条支撑条件

用 [v16](v16joint.md) 的软分母取向，改变全部有序母腿、旁观腿的支撑。记合并边 \(t=s_{ij}\)，旁观腿 k，\(H=s_{ijk},\,y=t/H,\ x=s_{ik}/(s_{ik}+s_{jk})\)。映射四体最小边 m 包含 H 在内，故
\[
 a=m/H\le1,\qquad y<a\ \Longleftrightarrow\ t<m .
\]
无迹项也按新域取。补偿 \(Z\) 仍乘 v13 的单位形状 \(L_b(y;a)\)，将其中原上界换为 a。设 \(c=(1,1,0)\)，\(p=cD+R(x)\)，
\[
 D=\sum_{v=x,1-x}\frac{\mathbf1_{(1-y)v>y}}{(1-y)v},\qquad
 R=((b-3)/2,\,-2+x(1-x),\,1-2x(1-x)/h).
\]
墙上取半。记 \(\bar R=\int_0^1[x(1-x)]^b R\,dx\)，\(d=\bar R+2c[\mathrm B(b,h)-1/b]\)。在正 b 上准确地取
\[
 Z=\frac c{b^2}+\frac{dH^{-b}}b-\bar R\,\mathrm B_a(b,2h)-cJ,\qquad
 J=\frac{\Gamma(b)^2\Gamma(h)}{\Gamma(1+3b)}
 -\int_{\substack{\alpha,\beta>a\\\alpha+\beta<1}}
 (\alpha\beta)^{b-1}(1-\alpha-\beta)^b d\alpha d\beta .
\]
这里不完全 Beta 未正规化。取 \(\alpha=(1-y)x,\ \beta=y\)，两软端积分是 Dirichlet 单纯形中 \(\beta<\alpha,\beta<a\) 的两倍。交换后只缺右式的小三角。当 \(a\ge1/2\) 后一项严格为零。这给出任意映射四体点上的 \(I_4\) 恒等式。固定 a 取零维数偏移，
\[
 Z_0=c\,\begin{cases}
 \ln^2a+2\mathrm{Li}_2(a)&a<1/2,\\
 \zeta_2&a\ge1/2
 \end{cases}
 +d(0)\,(a-\ln m).
\]
可直接对三角区域在 b=0 积分或对 a 微分并在半点连续匹配。此式只用于局域四维诊断。若 a 小，正 b 下取
\(J=2\mathrm B(b,h)a^b/b-a^{2b}/b^2+O_b(a^{1+b})\)，必须保留第二支。

孤立软或硬共线的有关反项在 m 有下界时全部开门，沿用 v16 的留数。非目标聚类若 t 不趋零而映射 m 趋零则必被排除。新方案可能触及 y=1，即孤立软腿本身作旁观。此时映射 m 若不小，则 D 归零，\(0\le1-y/a\le1-y\) 使四维补偿有界，正 b 的形状至多 \((1-y)^{-2b}\)，由辐射测度中的正幂压住。全域有交叠时还需逐面分析。

在 [三共线](v14triple.md) 的内旁观 \(H=m=S\) 上，旧墙 \(t<S^2\) 成为 \(t<S\)。外旁观为 \(t<S-t/r\) 的主阶。对于 [不同母腿](v13double.md)，质量 t,u 的墙在主阶一律为 \(t<u\)。[双软](v14soft.md) 固定比例时，软对合并总在支撑内，形状乘补偿在 b=0 次领。宽角软与硬合并、硬旁观则按真实软硬边与其余软腿最小边比较。以上仅为远离退化方向的门限。有限 y 的核也随之改变，不可将旧积分照搬。

## 2. 混合面在壳主部

沿 [v14mixed](v14mixed.md) 记母腿 P 劈成分数 x 与 \(1-x\) 的硬对，虚度 u，另添宽角软腿 \(w n\)。\(2n^0=1,\ A_i=2p_i\cdot n,\ m_0=\min A_i\)。令 \(d=ij\) 表示软偶极，以下 d 作下标时不再指正规矩。三硬边 \(H_d,\ c_d=(2F-N,N,N),\ C_P=F,F,N\)。剥掉硬树和软 eikonal，平均硬劈裂方位。固定分数和非退化方向，在 \(u,w\to0\) 且比值固定时：

* 裸树为对称化带色核 \(p_P(x,0)\)。若 \(P\notin d\)，软合并的两种取向之和带 \(\mathbf1_{w\min(A_i,A_j)<u}\)。若 \(P=i\)，逐个女儿分数 r 取 \(\mathbf1_{w\min(r A_i,A_j)<u}\)，乘 [v14 的支路](v14triple.md) Y 和该女儿色权 \((C_P+C_{\rm 女}-C_{\rm 伴})/(2C_P)\)。软映射后的原硬对边仍为 u 的主阶，因为同一方向的两项 \(O(w)\) 纵向反冲抵消。方位平均的硬劈裂权与此门限相乘，两个女儿的色权和为 1。
* 硬对合并若旁观是硬腿 l，权 \(W_l=(c_{Pl}-N\mathbf1_{d=Pl})/(2C_P)\)。支撑 \(u<wm_0\)，上界比值 \(a=wm_0/H_{Pl}\) 趋零。主部取上述小 a 两支。
* 若旁观为软腿，权 \(W_s=N\mathbf1_{P\in d}/(2C_P)\)，映射后软能量 \(w'=w/(1-y)\)。此时 \(H=u+wA_P,\ y=u/H,\ a=m_0/A_P\)，支撑为 \(y<a\)。在相对裸软流的规范下，须乘 \((1-y)^2\) 并取完整 \(p_P(x,y)+Z_P L_b(y;a)\)。下标 P 表示用 F 乘夸克列，或用 N、f 分别乘两胶子母腿列。映射后软流只依赖 w' 和方向，内横向张量的无迹项按方位积分为零。固定分数以外的延拓须单列，不能把内层 y 直接置零。

因此 \(u\sim w^2\) 不再是新支撑墙。若 \(A_P=m_0\) 则第三项完全没有有限比值墙。以上三类是 v11 四体色投影的局部推论。对光滑角窗先取相同三体测量。测试用真五体 120 标号除 12，五种软腿与六个硬对选法，事件平均再除 10，余下 3 抵消固定 g 时的 1/3，三种硬胶子位置转为三种劈裂母腿。没有另乘对数或阶乘。

## 3. 全维积分

取 \(\alpha=wA_j/H_d,\ \beta=wA_i/H_d\)。[单软测度](v9soft.md) 乘 eikonal 后为 \(kH_d^b(\alpha\beta)^b d\ln\alpha d\ln\beta\)，另有单位角平均。硬对用 \(k u^b d\ln u[x(1-x)]^b dx\)。先取正 b。裸树和软合并在单位 \(\alpha,\beta,u\) 盒上相减，剩下 \(0<u<H_d\min(r\beta,\alpha)\)，不触 P 时取 \(r=1\)。由 \(\alpha=r\beta\) 分割，
\[
 b^2\int_0^1\!\int_0^1(\alpha\beta)^b\min(r\beta,\alpha)^b d\ln\alpha d\ln\beta
 =r^b/2-r^{2b}/6 .
\]
这一步消除了方向折线。令 \(X_d=H_d^b\)，\(M_{Pj}\) 为标记女儿权乘 \(b r^{jb}\) 的分数矩，含 \([x(1-x)]^b\)。夸克取实际夸克分数 x，劈裂核 \(2/(1-x)-2+h(1-x)\) 乘 \((F-N/2)x^{jb}+(N/2)(1-x)^{jb}\)；胶子取对称带色核乘 \(x^{jb}\)。全部是 Beta 函数，\(M_{P0}=2C_P+bD_P\)，\(D_P=F d_q\) 或 \(Nd_g+f d_f\)。

硬合并则在**映射后**的软盒作延拓。软旁观情形，换 \((u,w)\to(y,w')\) 的对数 Jacobian 为 \(1/(1-y)\)，测度连同软流变为
\(w'^{2b}(w'A_P)^b y^b(1-y)^{1+2b}\)
乘对数微元和分数权，恰好是第 1 节测度。于是内积分给 \(C_P(w'A_P)^b+bD_P\)，已乘 \(b^2/k\)。硬旁观同理得 \(C_P H_{Pl}^b+bD_P\)。若映射后的软能量已不小，**定义**延拓为该内积分，等价地可把上界 a 截至 1 后携同补偿使用。两种盒的有限差已固定，不能擅自改一个上界。软旁观插入多一次 \((w'A_P)^b\) 在对应单位盒给 \(X_d/2\)。

因此整个延拓乘 \(b^4/(Fk^2)\) 后是三体投影 \(\mathcal T[A-B]\)，
\[
\begin{aligned}
 A&=\sum_{P,d}c_d X_d^2
 \begin{cases}
 M_{P1}/2-M_{P2}/6,&P\in d,\\
 M_{P0}/3,&P\notin d,
 \end{cases}\\
 B&=\sum_{P,d}c_d X_d
 \left[bD_P+\tfrac12\sum_{l\ne P}
 (c_{Pl}-N\mathbf1_{d=Pl})X_{Pl}+
 \tfrac N4\mathbf1_{P\in d}X_d\right].
\end{aligned}
\]
\(\mathcal T\) 按 [v9dipole](../src/v9dipole.py) 的三组测量根逐项 Beta 和高斯超几何。一般开角可复算。四极除 \(\mathcal T_0[1]\) 按 FFF、FFA、FAA、FFf、FAf 为 \((-4/3,-8/9,-1/9,0,0)\)，因接触 P 时 \(M_{Pj}(0)=2C_P-Nj/(1+j)\)。这是含端点延拓的极点。

## 4. 与 v15 外偶极的扣重

按 v10，取正规矩 \(\widehat M_{Pj}=M_{Pj}-(2C_P-Nj/(1+j))\)，即每个分数端先扣自身幂次的单位盒。B 只留 \(bD_P\)。得 \(\widehat A-\widehat B\)，三极除树为 \((4,40/9,11/9,-8/9,-4/9)\)（变量为 b）。它仍在母腿软盒内。现将软合并投影从有门限的母腿盒转到 v15 无门限的女儿盒。固定 r 的女儿盒为 \(0<\alpha<r,\ 0<\beta<1\)。两步均用 \(u<1\)。

1. 在女儿盒恢复被门限排除的三角积分，给 \(G=(rH_d)^{2b}/3\)。
2. 移除母腿盒超出的 \(r<\alpha<1\) 条带。此时总由 \(r\beta\) 选中，故 \(S=H_d^b(1-r^b)[1-(rH_d)^b/2]\)。

两项剥去 \(b^{-3}\)，再按上述正规矩求和，结果为
\[
 \widehat A-\widehat B-\widehat G+\widehat S
 =-\sum_{P,d}c_d X_d\,
 (\mathbf1_{P\in d}\widehat M_{P1}+\mathbf1_{P\notin d}\widehat M_{P0})
 =-b(UD+E).
\]
最右式用 [v15forest](v15forest.md) 记号，恰好是 [v14weld](v14weld.md) 的 external 与 disjoint_soft 之和取负。内偶极 J 仍按三共线处理。此等式把一个带真实排序墙的混合面与既有积分反项直接连接。条带只用于换约定，不能再加进该版本 K。此处没有完成双软、三共线及实际物理边界上所有局域差分的统一求积。

## 5. 实算检查

* [全色程序](../src/v17joint.py) 用不含外部谱值的五组颜色点取系数，第六组检验。九角以两种复圆提取 \(b^{-4}\) 至常数，[结果](../results/v17joint.json) 输出的是各颜色单项式的系数，F 已计入。[转移程序](../src/v17joint_match.py) 的[结果](../results/v17joint_match.json) 与 v14weld 换回 b 后最大缩放差 \(1.65\times10^{-14}\) 以内。
* [三组积分复查](../src/v17joint_check.py) 在正 b 用三角 Jacobi 积分求 J，另在固定 y 下积软分数并连同形状直接求积，乘 \(b^2\) 后绝对差 \(2.22\times10^{-14}\) 以内。初版从接近 1 的不完全 Beta 上限正算，\(b=1/4\) 时误差曾达 \(6.14\times10^{-9}\)，改从补集求值。对标记和未标记分数按真实分段作三维积分，差 \(1.12\times10^{-15}\) 内。角积分不用超几何，从两能量消去角根后直接做 150 阶 Gauss，再提复圆，九角至常数在 \(1+|\mathrm{ref}|\) 下最大缩放差 \(2.05\times10^{-12}\) 以内。该项只独立检查角投影，共用第 3 节色代数。[数据](../results/v17joint_check.json)。
* [在壳检验](../src/v17joint_local.py) 用 v14 的 128 位全迹内积、四体色树和独立的 v13 Hessian。四维在两种硬构型上取 \(x=.39\)，五个固定 \(u/w\) 和 \(u=.28w^2\)。四方位平均，在局部无权、C 参数及 \(2z^3(1-z)\) 下比较。按 1 加最大裸树及最大主部缩放，\(w=10^{-9}\) 的分项最大误差低于 \(1.80\times10^{-7}\)，相减后低于 \(1.34\times10^{-7}\)。另取单个方位近孤立共线、软、软共线做无平均检查。[数据](../results/v17joint_local.json) 中存无权数组和跨三权误差。射线检验不等于全域余项界。

~~~bash
export PYTHONPATH="$PWD/build/lib:$PWD/src" OPENBLAS_NUM_THREADS=1
python src/v17joint.py && python src/v17joint_match.py
python src/v17joint_check.py && python src/v17joint_local.py
python tests/v17joint_test.py
~~~
