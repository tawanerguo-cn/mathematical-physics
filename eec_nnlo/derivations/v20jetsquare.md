# 四体投影中含两次同一三腿质量的六组积分

[精确结果](../results/v20jetsquare_answer.json) 按 [原始分组](../src/v20jet4.py) 的零基编号给出。每组含 \(8e^{-3\gamma_E b}/[h\Gamma(h)^3]\) 和两个 \(\Gamma(h)/\pi^h\) 的横向测度，\(b=-\epsilon,\ h=1+b\)。六组共 12174 行，FFf 占 2622 行。下表的 0 指该色无输入。

|编号|I|J|FFF|FFA|FAA|FFf|FAf|
|---:|---|---|---:|---:|---:|---:|---:|
|47|7,7,15|空|159|329|0|174|0|
|48|7,7,15|7|0|0|730|335|519|
|49|7,7,15,15|空|305|746|1168|802|818|
|102|13,13,15|空|163|329|0|174|0|
|103|13,13,15|13|0|0|730|335|519|
|104|13,13,15,15|空|305|746|1168|802|818|

六组相加后，FFf 的 \(b^{-4}\) 为零，余下各项为
\[
\begin{aligned}
K_{\rm FFf}={}&\frac{206}{45b^3}-\frac{223141}{2700b^2}
+\frac{1}{b}\left(\frac{128632511}{162000}+\frac{169\pi^2}{90}\right)\\
&-\frac{64370463931}{9720000}
+\frac{2948597\pi^2}{10800}-\frac{15526\zeta(3)}9\\
&+b\left(\frac{30725315484251}{583200000}
-\frac{2004352687\pi^2}{648000}-\frac{3963523\zeta(3)}{540}
+\frac{2819773\pi^4}{10800}\right)+O(b^2).
\end{aligned}
\]
其它色的小计见下表。文件中的 b 和 epsilon 字段均含五色精确式，列按 \(-4,-3,-2,-1,0,1\) 排列。这里不含其它分母和环图。

|色|\(b^{-4}\)|\(b^{-3}\)|\(b^{-2}\)|\(b^{-1}\)|\(b^0\)|\(b^1\)|
|---|---:|---:|---:|---:|---:|---:|
|FFF|0|1.222222|−13.504630|80.615218|−347.320811|1255.727215|
|FFA|−2.666667|29.555556|−158.746335|557.284922|−1504.511429|3865.939320|
|FAA|0|−0.422222|14.173241|−178.487814|1497.633641|−10313.026361|
|FFf|0|4.577778|−82.644815|812.560769|−6001.575403|38765.596601|
|FAf|0|−3.066667|40.714074|−312.369640|1943.690161|−11490.100061|

## 固定四体质量

用原编号记 \(D_{ij}=|p_i-p_j|^2,\ s_{ij}=x_i x_jD_{ij}\)。令 \(Q=\sum s_{ij}\)，\(T\) 是三腿总质量平方，\(n\) 是 I 中 15 的重数。给原表补回
\[
 d_{01}=n-1-\sum_{ij\ne01} d_{ij},\qquad
 m_i=X_i+{\bf1}_{i=0,1}-\sum_{j\ne i}d_{ij}.
\]
角函数 \(\prod D_{ij}^{d_{ij}}/(T^2 Q^n)\) 对平方尺度为 \(-3\) 次齐次。把两个探测器固定为 \(0,e\) 等价于加入第三个横向积分和 \(\delta(1-D_{01})\)，归一测度为 \(\Gamma(h)d^{2h}p/\pi^h\)。整体平方尺度 \(\lambda\) 的积分元是 \(\lambda^{3h-1-3}d\lambda\)，因而也可用 \(\delta(1-Q)\) 并乘 \(D_{01}^{-3b}\)。余下的分子成为
\[
 \prod x_i^{m_i}\prod s_{ij}^{d_{ij}}(x_0 x_1/s_{01})^{3b}.
\]

光锥分量取 \((x_i,x_i p_i,x_i |p_i|^2)\)，整体平移到 \(\sum x_i p_i=0\)。消去质量壳的负分量，横向 Jacobian \(x_i^{2h}\) 与 \(1/x_i\) 就给出原测度中的 \(x_i^{2h-1}\)。故现在是单位质量的四体相空间。去掉分子分母后的总量可以直接由横向二次型的行列式 \(\prod x_i\) 求得
\[
 L=\frac{\Gamma(h)^3}{\Gamma(3h)}
 \int_{\Delta_3}\prod x_i^{h-1}d^3x
 =\frac{\Gamma(h)^7}{\Gamma(3h)\Gamma(4h)}.
\]

以下只在三腿簇内用局部标号 \(i=0,1,2\)，分别对应原来的 \((0,1,2)\) 或 \((0,2,3)\)。外腿记为 \(w\)。置 \(y_i=s_{jk}/T\)，其中 \(j,k\) 是另两条内腿。由两体相空间和三体 Dalitz 测度，T 服从 \(\mathrm B(2h,2h)\) 分布，\((y_0,y_1,y_2)\) 服从 \(\mathrm{Dir}(h,h,h)\)，两者独立。前者的密度来自 \((1-T)^{2h-1}\) 乘三体尺度 \(T^{2h-1}\)，后者来自三体 Gram 行列式的 \(b\) 次幂。

在三腿簇静系记 \(\hat k_i,\hat w,\hat N\) 为各内腿、外腿和光锥方向。定义
\[
 z_i=1-y_i,\quad V_i=\frac{z_i}{2}(1-\hat k_i\cdot\hat N),\quad
 U_i=\frac{z_i}{2}(1-\hat k_i\cdot\hat w),\quad
 t=\frac{1+\hat N\cdot\hat w}{2}.
\]
则 \(\sum V_i=\sum U_i=1\)。以 \(s=\sum_{\rm in}x_i\) 代替 T，
\[
 x_i=sV_i,\quad x_w=1-s,\quad s_{iw}=(1-T)U_i,\qquad
 T=\frac{s(1-t)}{1-st}.
\]
从总静系到簇静系，光锥方向的原均匀测度变成 \((s^2/T)^h d\Omega_{\hat N}\)，这是由零质量动量的不变测度 \(E^{2h-1}dE\,d\Omega\) 得到的。其余均匀角中 t 的权为 \([t(1-t)]^b/\mathrm B(h,h)\)。

记 \(a_i=d_{jk},\ k_i=d_{iw},\ A=\sum a_i,\ B=\sum k_i=n-1-A\)，\(\delta=1\) 表示 7 簇，\(\delta=0\) 表示 13 簇。把 \(L\) 除去上面三个分布的归一积分，得到 \(\Gamma(h)^2/\Gamma(2h)\)。乘原总因子后，每项只需积分
\[
 \frac{8e^{-3\gamma_E b}}{h\Gamma(h)\Gamma(2h)}
 \frac{s^{\alpha+6b}(1-s)^{\beta+2b}t^b(1-t)^{A-1+(2-3\delta)b}}
 {(1-st)^n}
 \,\prod_i y_i^{a_i+b}\, y_2^{-3\delta b}
 \left\langle \prod_i V_i^{m_i}U_i^{k_i}
  V_0^{3b} V_1^{3\delta b}U_0^{-3(1-\delta)b}\right\rangle .
\]
这里的测度为 \(ds\,dt\,dy_0dy_1\)，\(\alpha=A+\sum_{\rm in}m_i-|J|,\ \beta=1+B+m_w\)。原表中的颜色系数及 \(b^j\) 另乘。尤其 \((1-st)\) 的幂恰为 \(-n\)，没有 b 的移位。

## 两种旋转平均

[几何程序](../src/v20jetsquare.py) 逐行验证簇内 \(m_i\) 和全部 \(k_i\) 非负，且 \(\alpha,\beta\) 非负。7 簇有 \(B\le 2\)。固定 \(\hat N\)，绕它转动外腿，置 \(c_i=z_i-2V_i\)。条件均值与协方差为
\[
 \bar U_i=(2t-1)V_i+(1-t)z_i,\qquad
 {\rm Cov}(U_i,U_j)=\frac{t(1-t)}{2h}\left(z_i z_j-2Y_{ij}-c_i c_j\right),
\]
其中 \(Y_{ij}=s_{ij}/T,\ Y_{ii}=0\)。代入 \(V_2=1-V_0-V_1\)，只余两个幂 \(V_0^{p+3b}V_1^{q+3b}\)。

13 簇先固定 \(\hat k_0\)，再绕它旋转整个三角形。置 \(v=V_0/z_0,\ u=U_0/z_0,\ a=y_2/z_0\)。有
\[
 \bar V_1=a+(z_1-2a)v,\qquad \bar U_1=a+(z_1-2a)u .
\]
第二腿由和为 1 确定。第一腿的 V、U 协方差矩阵为
\[
 \frac{y_0y_1y_2}{2h z_0^2}
 \begin{pmatrix}4v(1-v)&2(v+u-2vu-1+t)\\2(v+u-2vu-1+t)&4u(1-u)\end{pmatrix}.
\]
共用的横向单位向量在第二腿前变号。含它的因子数最多为 3，奇数阶平均为零。余下的非整数幂是 \(v^{p+3b}u^{q-3b}\)。

两种情况都用同一个球面积分。若 \(\lambda_A=(1-\hat n\cdot\hat A)/2\)，则
\[
 \left\langle\lambda_A^P\lambda_B^R\right\rangle_{\hat n}
 =\frac{\mathrm B(h+P,h+R)}{\mathrm B(h,h)}
 {}_2F_1\left(-P,-R;h;\frac{1+\hat A\cdot\hat B}2\right).
\]
此式可将两幂先用一个 Feynman 参数合并，再对合成轴的极角作 Beta 积分并展开得到。7 簇的自变量为 \(q_*=y_0y_1/(z_0z_1)\)，同时要乘回 \(z_0^P z_1^R\)。13 簇的自变量就是 t，额外的 \(z_0^{3b}\) 和 \(z_0^{-3b}\) 抵消。

## 约化与精确系数

[有理约化程序](../src/v20jetsquare_reduce.py) 先移去 Gauss 的整数参数。记 \(\theta=q\partial_q\)，用
\[
 (c-a)F(a-1,d;c;q)=(c-a-dq)F(a,d;c;q)+(1-q)\theta F(a,d;c;q).
\]
余下基底 \((F,\theta F/b)\) 取 \(F={}_2F_1(-3b,\nu b;1+b;q)\)。7 簇用 \(\nu=-3\)，13 簇用 \(\nu=3\)。其对数导数矩阵为 b 乘
\[
 M_0=\begin{pmatrix}0&1\\0&-1\end{pmatrix},\quad
 M_1=\begin{pmatrix}0&0\\3\nu&4-\nu\end{pmatrix}
\]
分别配 \(d\log q,d\log(1-q)\)。

s 积分提出 \(\mathrm B(6b,1+2b)\)，因此剩余整数幂从 \(\alpha+1\) 起。对 \(1-st\) 做多项式除法，只余 \(1,H={}_2F_1(1,6b;1+8b;t)\)。二次分母由 \(1+t\partial_t\) 生成。H 满足 \(t(1-t)H'=b(8+(-8+6t)H)\)。将 \(t^b(1-t)^{(2-3\delta)b}\) 吸入 \((1,H)\)，13 簇再与上述二元 Gauss 基做张量积。若所得系统为 \(dY=b(A_0d\log t+A_1d\log(1-t))Y\)，则 \(I_j=b\int t^jYdt\) 满足
\[
 ((j+1)I+bA_0)I_j=((j+2)I+b(A_0+A_1))I_{j+1}.
\]
对 \(1-t\) 交换两端，保留 \(I_{-1}\)。在 \(t=0\) 的独立幂为 \(t^b\)，首项向量分别为 \((1,1)\) 或 \((1,0,1,0)\)。

13 簇的 y 积分直接为两个 Beta。7 簇令 \(x=y_1,\ y=y_2,\ r=y_0\)。Gauss 基乘上
\[
 [xr\,y^{-2}(1-x)^3(1-r)^3]^b,\qquad
 q_*=\frac{rx}{(1-r)(1-x)},\qquad 1-q_*=\frac y{(1-r)(1-x)}.
\]
先对 r 的四个根 \(0,1-y,1,-y\)，再对 y 的三个根 \(0,1,-1\) 用简单极点约化。具体分部积分与[前一类分母](v20jetone.md)相同，矩阵已改。令 \(r=(1-y)\lambda\)，在 \(y\to1\) 有 \(q_*\to0\)。四个根下的两分量留数积分依次给出边界向量
\[
 (1-y)^{2b}\frac{\Gamma(h)^2}{\Gamma(1+2b)}
 (1,0,-1,0,0,0,0,0)^{\rm T}.
\]

四个积分各至多提出一个 \(1/b\)。归并所有与整数移位无关的因子，7 和 13 两簇的总乘数依次为
\[
 \frac{4e^{-3\gamma_Eb}\Gamma(1+6b)\Gamma(1+4b)^2}
 {3b^4 h(1+8b)\Gamma(h)\Gamma(1+8b)^2},\qquad
 \frac{4e^{-3\gamma_Eb}\Gamma(1+6b)\Gamma(1+4b)\Gamma(1-2b)}
 {3b^4 h(1+2b)\Gamma(1+8b)\Gamma(1+3b)}.
\]
故[精确传输](../src/v20jetsquare_exact.py) 只需权五。使用 \(0,1,-1\) 的有序积分和 shuffle、stuffle、对偶关系后，各组色均无未求值的常数。

## 交叉检验

1. [复圆检验](../results/v20jetsquare_numeric.json) 与精确式共享约化矩阵和有理 Taylor 表，另用 Frobenius 级数和 Mellin 递推，取 20 个复圆节点。22 个组色、每项六阶系数的最大 \(|u-v|/(1+|v|)\) 小于 \(5.6\times10^{-29}\)。
2. [原探测器坐标检验](../results/v20jetsquare_check.json) 从每组共取 19 个原始单项，系数置为 1，包括标量、二阶外腿张量和 \(D_{23}^{-1}\)。参考端直接平移 u、v，用高斯矩和径向 Beta 积分。13 簇另用一个 Feynman 参数合并两种质量，最后数值积分两个参数。7 簇在 \(b=3/17\) 的最大相对差小于 \(5.6\times10^{-15}\)。13 簇在 \(b=11/17\) 用 24、48、96 阶 Jacobi 求积，最大相对差分别小于 \(1.7\times10^{-9},1.1\times10^{-11},4.2\times10^{-12}\)。比较的是维数亚纯延拓值。此检查未逐条覆盖含交叉内角分母的单项。
3. [全组终止求和](../results/v20jetsquare_third.json) 与主算法共享簇坐标和二阶张量公式。在 \(b=1/3\) 角 Gauss 的首个上参数为非正整数，y 积分化为有限个 Dirichlet 积分。s、t 联合展开 \(1/(1-st)^n\)，记相应的 Beta 参数为 \((a,d),(c,e)\)。此时 \(a\) 与 \(k=c+e\) 为整数。若 \(a\ge k\)，级数系数含多项式 \((j+k)_{a-k}(j+1)_{n-1}\)，改用二项式基即可按 Beta 求和。若 \(k=a+1\)，原表总有 \(n=1\)，多出的 \(1/(j+a)\) 对应一个对数积分，结果是 Beta 和 digamma。该路线绕开整数移位、两层分部积分和微分方程。主算法取 \(b=1/3+10^{-16}\) 避开个别有理递推的可去奇点，此差值也进入比较误差。

第三项检验覆盖六组的全部 22 个非空颜色投影，最大 \(|u-v|/(1+|v|)\) 小于 \(1.8\times10^{-15}\)。这些数值误差是两条路线的实测差值，未作严格区间包围。

在项目根目录将 build/lib、src 依次放入 PYTHONPATH，设 OPENBLAS_NUM_THREADS 为 1。运行顺序如下。

~~~text
python src/v20jetsquare_reduce.py
python src/v20jetsquare_exact.py
python src/v20jetsquare_numeric.py
python src/v20jetsquare_check.py
python src/v20jetsquare_third.py
python tests/v20jetsquare_test.py
~~~
