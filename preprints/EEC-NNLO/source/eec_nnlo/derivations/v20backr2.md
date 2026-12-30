# 背对背裸 RV 的 \(m=2\) 无显式对数项

本页记录计算方法。单独的逐轴有限部尚未包含末节的尺度转换项。在两部分相加前，不能将它当成裸 RV 的物理系数。

## 固定总横动量的两组坐标

沿用 [快度矩](v20backrad_rv.md) 的 \(W=|k_2+k_3|^2\)，以 \(t=k_2/\sqrt W,\ e=(k_2+k_3)/\sqrt W\)，\(X=t^2,Y=(e-t)^2\)。此处测量腿改标为 0、1。定义 \(Q=(1+u_2+u_3)(1+v_2+v_3)\)，\(u_iv_i=k_i^2\)。在 \(z^{5h}E\) 的 \(y^\alpha\) 矩中取 \(\alpha=-1-n-2b+\delta\)，正交角测度 \(d^{2h}t/\pi^h\)。外权为
\[
 \frac{e^{-3\gamma_Eb}\cos\pi b}{2h\Gamma(h)}
 \,W^{1-n+\delta} Q^{-3+n-3b-\delta}\,d\log W\,d\log x\,d\log y .
\]
本页公式的纵向变量 y 与端点变量同名，仅在本页局部使用。给 [高斯扇面](v20backfan.md) 的 \(m=2\) 原始轴重新标号后，得到两类硬圈坐标，均无圈参数缩放。
* 同向 T 有 1000 条。取 \(u_2=x,\ u_3=y,\ v_2=WX/x,\ v_3=WY/y\)。
* 对向 D 有 995 条。取 \(u_2=x,\ v_3=y,\ v_2=WX/x,\ u_3=WY/y\)。

记 \(P=x+y,\ S=1+P,\ B=1+x,\ C=1+y\)。T 区有
\[
 A=X/x+Y/y,\quad f=PA-1,\quad G=SA-1,\quad
 s_{23}=W f,\quad s_{123}=WG,\quad Q=S(1+W A).
\]
D 区有
\[
 s_{23}=xy+W(X+Y-1)+W^2XY/(xy),\qquad Q=(B+WY/y)(C+WX/x).
\]
圈量与 [m=4](v20backm4.md) 相同。硬圈的 \(\Gamma(a-b)F^{b-a}\) 只需作一阶普通 Taylor，导数为 \(-\Gamma(a+1-b)F_0^{b-a-1}F_1\)。对原始逐项先取 b 实部足够大，保证 \(F_0\) 的零面不产生同斜率的圈极。再对终值作亚纯延拓。

## 横动量积分

D 区只含 \(X,Y\) 的整数幂。T 区利用 \(PG-Sf=1\)，再利用 \(P(X/x+Y/y)-f=1\) 或 \(S(X/x+Y/y)-G=1\)，把任意单项拆成双分母。\(X,Y\) 给通常的无质量泡 G 函数。\(X,f\) 则用
\[
 f=\frac{P^2}{xy}\left(t-\frac{x}P e\right)^2 .
\]
\(X,G\) 的第二条线有质量，
\[
 G=\frac{SP}{xy}\left[\left(t-\frac{x}P e\right)^2+\frac{xy}{SP^2}\right].
\]
若 X 为非负整数幂，可作径向矩。若余式为 \(X^{-a}G^{-c}\)，其中 \(a,c\ge1\)，则
\[
 \frac{\Gamma(a+c-h)}{\Gamma(a)\Gamma(c)}
 \left(\frac{xy}{SP}\right)^c
 \left(\frac{x}{SP^2}\right)^{h-a-c}
 \int_0^\infty \lambda^{a-1}(1+\lambda)^{a+c-2h}
 [y+P B\lambda]^{h-a-c}\,d\lambda.
\]
另一方向交换 \(x,y\)。[逐项表](../src/v20backr2_taylor.py) 和 [正半轴次序](../results/v20backr2_atlas.json) 共用同一圈链与置换。含额外角变量的候选有 335 条，合并后全部 154 个图组各找到至少一个线性次序。

## 对角面和有限部的转换

记 \(\mathcal I(a,c)\) 为用 \(x^a y^c\) 正规化的单个硬区积分，先保持原始横动量和圈参数。对于 \(x=0,y=0\) 依次作有限部，记
\(J=\operatorname{CT}_{c=0}\operatorname{CT}_{a=0}\mathcal I(a,c)\)。
另记
\[
 R_x(c)=\operatorname{Res}_{a=0}\mathcal I(a,c),\qquad
 R_y(a)=\operatorname{Res}_{c=0}\mathcal I(a,c),\qquad
 R_P(a)=\operatorname{Res}_{a+c=0}\mathcal I(a,c).
\]
最后一个量在 D 区为零。在 T 区将 \(x=r y\)，取 y 总尺度的零阶，剩余积分携带 \(r^a\)。对一般 b，先取实部足够大，碰到圈零面的区域已受 \(F_0^b\) 调节。外分母只含 \(x,y,1+x,1+y,P,S\) 及它们的乘积。故仅上述三个方向影响这一有限部。从 \(x<y\) 和 \(y<x\) 两区的定义看，\(\mathcal I\) 在原点的极点至多二重。定义 \(A=\operatorname{Res} R_x,\ B=\operatorname{Res} R_y\)。直接部分分式得
\[
 \operatorname{Res} R_P=A-B,\qquad
 \operatorname{CT}_{a=0}\mathcal I(a,c)=
 J-\frac{A-B}{c^2}+\frac{\operatorname{CT}R_y+\operatorname{CT}R_P}{c}+O(c).
\]
反序有限部减去 J 正好是 \([a^1]R_P(a)\)。

回到物理矩，给全局 \(v_2,v_3\) 加独立复幂。若这两条腿同向且均取 u 为硬变量，则移位后的 \(\delta\) 极点在 \(-a-c\)，留数中的乘子为 \((XQ)^a(YQ)^c x^{-a}y^{-c}\)。这里已经只取无显式对数的谱项。若两条均取 v 为硬变量则没有额外乘子。对向时只给取 u 的那条腿额外乘子。为允许逐族换向，对 \(u\) 或 v 作全局调节以及对 \(a,c\) 的两种取有限部次序平均。记 \(L_X=\log(XQ),L_Y=\log(YQ)\)。将算子作用的乘子写在方括号内，指标 0 表示 CT，指标 1 表示取一次系数。每个 T 区在 J 上还应加
\[
 \frac12R_{P,1}[1]
 -\frac12\{R_{x,0}[L_X]+R_{y,0}[L_Y]\}
 -\frac14 R_{P,0}[L_X+L_Y]
 +\frac14(A+B)[L_XL_Y]
 -\frac18(A-B)[L_Y^2-L_X^2].
\]
D 区只留含 \(R_x,R_y\) 的两项。所有对数乘子须在取 W 的 Taylor 系数以前插入。完成加法后，\(z^{5h}\) 的去除对次幂增加 \(5h\) 倍首幂。

额外 \(\log X\) 插入可用第三条线 \(X^{-\eta}\) 的负导数处理。若另两条线为 \(Y, (t-q e)^2\)，取 Y 的参数为 1，新的三角型
\(F=s+t q^2s+t(1-q)^2,\ H=1+s+t\)。
消 s 后两者的结式为 \((1+qt)^2\)。若另两条线为 \(Y, Y+r X\)，对应 \(F=(s+rt)(1+t)\)。两种情况保持线性约化。

## 以一个剩余快度比求重合项

继续用 \(k=1-n\)。沿用[三间隔计算](../src/v20backrad_rvwide.py) 的原始源选择。对 Q 的共同指数加 \(\lambda\)。取两个零间隔时，剩余间隔和方向一样保持原值。记 Taylor 后的权为 \(w_0+\lambda w_1+\lambda^2 w_2\)，不包括首项 \(Q_0^\lambda\)。所需的两个 Taylor 次数各至多 1，所以[重合源](../src/v20backr2_faces.py) 可精确使用 \(\lambda=0,b,2b\) 三个值恢复。程序不先丢掉角积分在 \(\lambda=0\) 消失的项，角对数常将它们复活。

在外间隔自由的两个区域，单个剩余纵向硬变量记为 r，软旁观腿的横动量平方记为 \(X_s\)。同一个物理区域在相邻的 T 图和 D 图各有一次，对应上面的 \(-1/2\) 两次。因此只需在实际区域乘
\[
 -\partial_\lambda\left[X_s^{\lambda}(1+r)^{\lambda}
 (w_0+\lambda w_1+\lambda^2 w_2)\right]_{\lambda=0}.
\]
其它因子是 \(X,Y\) 的整数幂、\((1+r)^{-3b}\) 以及 [RV 一自由间隔](v20backrad_rv.md) 的有限圈函数和外能量权。对它们的 [Gamma 移位和调节有限部](../src/v20backr2_gamma.py) 保留至权五。插入显式 \(L=\log(1-z)\) 时再乘 \(e^{\lambda L}\)。

在中间间隔自由的区域，取 \(r=v_3/v_2\)，此处 \(X,Y\) 对应原始未置换的腿 2、3。对角面上的两条 T 分别在 u 硬或 v 硬。令 \(s,t\) 为两种情况中固定圈链后纵向能量的置换符号。按 \(x,y\) 的有限部次序，两种情况中的 \(x/y\) 即
\[
 \left(\frac{Xr}{Y}\right)^s,\qquad r^{-t}.
\]
令 \(\mathcal Z(\eta)\) 为原始中间间隔在乘 \(r^\eta\) 后的余轴积分，\(Z_j=[\eta^j]\mathcal Z(\eta)\)，\(j=-1,0,1\)。原始变量下 \(r=0,\infty\) 的常数项分别记作 \(a_0,a_\infty\)，则 \(Z_{-1}=a_0-a_\infty\)。记 \(D=L_X-L_Y=\log(X/Y)\)，此处 \(L_X,L_Y\) 还可以一同加 L。把 T 区公式按两个取向相加，除已算的外间隔外，还需
\[
 \frac{s-t}{2} Z_1[1]+\frac12 Z_0[sD-L_X-L_Y]
 +\frac12(a_0+a_\infty)[L_XL_Y]
 +\frac14(a_0-a_\infty)[sD^2-D(L_X+L_Y)] .
\]
从 \((X/Y)^{s a}\mathcal Z(sa)\) 和 \(\mathcal Z(-ta)\) 展开到 a 的一次即可得到。该面上 \(Q_0=1\)，但 \(w_1,w_2\) 不可删除。以上等式按是否含 \(L^0,L^1,L^2\) 同时求值，不用已知的较高次对数反解常数。

此时角积分的另外两种分母为
\[
 A_r=Y+r X,\qquad C_r=(1+r)A_r-r .
\]
[端点程序](../src/v20backr2_corner.py) 直接取两种 r 展开的常数项。另一部分用[中心区积分](../src/v20backr2_center.py) 处理 \(Z_1,Z_0\)，先将每项降到 \(X,Y\)、\(X,A_r\)、\(X,C_r\) 或后两种的镜像。若单项还带一个缺失分母的对数，可给该分母独立的指数 \(\eta\)。积分的通式为
\[
 \frac{\Gamma(\nu+\eta-h)}{\Gamma(\eta)\prod_i\Gamma(\nu_i)}
 \int_0^\infty \alpha^{\eta-1} H^{\nu+\eta-2h}
 F^{h-\nu-\eta}\,d\alpha\cdots,\qquad \nu=\sum_i\nu_i.
\]
固定另一条参数为 1。对负的 \(\eta\) 导数取零，得到 \(\alpha=0\) 处的 \(\log(F/H)+\psi(1)-\psi(\nu-h)\) 插入减去无插入的 \(\alpha\) 有限部。若对数伴随 \(\alpha\) 对应边的非负整数幂 m，改在 \(\eta=-m\) 取值，边界改用 \([\alpha^m]\)，并把 \(\psi(1)\) 改为 \(\psi(m+1)\)。[对数联络](../src/v20stage.py) 的留数矩阵下三角元可直接携带一次对数插入。

[高次对数交叉检查](../src/v20backr2_sum.py) 只读取这三类重合项。将 \(L^1,L^2\) 分别与 [一自由间隔](../results/v20backrad_high_rvone.json) 和 [全饱和](../results/v20backrad_high_rvtop2.json) 比较，两种整数阶和所有颜色一直到 \(b^0\) 全部相符。[重合项表](../results/v20backr2_overlap.json) 也包含 \(L^0\)，但该列还须加入主积分。


## 当前断点

[检查点清单](../results/v20backr2_archive.json) 覆盖原始 929 个族、1995 条轴。编号 0 至 66 的全部二线、三线、四线圈主积分已经到 \(b^0\)，按组存有 4826 个 Laurent 记录。67 至 74 为剩余的 8 组对向五边形，75 至 80 为 6 组同向五边形。尚无本分支的 \(L^0\) 物理总和。

[额外源检查](../src/v20backr2_extra.py) 补取了较高对数计算未用的 5950 个五次和 72 个六次 b 项。对没有存储的饱和方向，另从原始圈迹筛查了 47 个方案。重合项的最大极阶为五，故五次输入仅需检查归一后常数。外间隔和双端常数均为零，中心区仅剩两个候选，横动量积分后同样为零。[归档检查](../tests/v20backr2_archive.py) 复核这些条件和全部已保存组的索引，给出 SHA-256。

在 eec_nnlo 目录设好项目的 Python 路径即可单核续跑。五边形驱动在每个颜色和角函数后保存，可跳过已完成项。本轮该驱动仅作语法检查，运行时间和峰值内存尚待实测。按四线组实耗约 2 至 92 秒及轴数增长，五边形合计暂估 1 至 4 小时。

~~~powershell
$env:PYTHONPATH="$PWD\build\lib;$PWD\src"
$env:OPENBLAS_NUM_THREADS=1
python src/v20backr2_pent.py
python src/v20backr2_sum.py
python tests/v20backr2.py
python tests/v20backr2_archive.py
~~~

[汇总程序](../src/v20backr2_sum.py) 必须读齐 81 组。完成后由[验证程序](../tests/v20backr2.py) 对照独立的五阶至三阶极点。已单独检验的六个有质量横向积分在 \(h=1.36\) 时，与直接 Laplace 高斯表示的最大相对差为 \(3.61\times10^{-22}\)。该数值检查只覆盖局部角积分。

