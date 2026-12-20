# 五体 \(q\bar q ggg\) 的四维 Abelian 螺旋度平方

[单头文件](../src/v20purespin.hpp)计算本页的 \(N\)。投影是 \(C_F^3\) 中无同味交换的 \(q\bar q ggg\) 切口。沿用[原始 Dirac 迹与 Wick 配对](abel5.md)的 \(H_4\)，已对末态自旋、四维物理极化和守恒矢量流求和。记总动量平方为 \(H\)，允许 \(H\ne1\)。定义
\[
 \boxed{\ N=(AB)^2\left(\prod_{i=0}^2 u_i v_i\right)\frac{H_4}{192}\ } .
\]
这里 \(192=3!\,2^3\,4\)，分别对应全同胶子、\(a=\alpha_s/(2\pi)\) 下的测度换算和 Born 自旋迹。按[归档核的约定](pure5.md)，\(H_4/192=\mathrm{A345q}/24\)。函数的输入直接给出未定标的两腿不变质量，输出没有再除 \(H^3\)，未含测量、角 Jacobian 或求和重数。四维实图单独有红外奇点，维数正则化的高阶项及其它切口需要另行处理。

## 一、先吸收外腿的共线分母

写 \(p\cdot\sigma=\lambda\lambda^\dagger\)，其中
\[
 \lambda_a=(\sqrt A,0)^t,\quad \lambda_b=(0,\sqrt B)^t,\quad
 \lambda_i=(\sqrt{u_i},\sqrt{v_i}\,e^{i\phi_i})^t,\quad
 z_i=\sqrt{u_i v_i}\,e^{i\phi_i}.
\]
\(a,b\) 分别表示夸克、反夸克，\(i=0,1,2\) 表示胶子。下文的 \(z_i\) 仅为旋量矩阵元。两腿质量为
\[
 s_{ab}=AB,\quad s_{ai}=Av_i,\quad s_{bi}=Bu_i,\qquad
 d_{ij}=s_{ij}=
 \left|\sqrt{u_i v_j}\,e^{i\phi_j}-\sqrt{u_jv_i}\,e^{i\phi_i}\right|^2.
\]
对胶子子集 \(S\) 记 \(U_S,V_S,Z_S\) 为 \(u,v,z\) 的和，
\(d_S=\sum_{i<j\in S}d_{ij}=U_S V_S-|Z_S|^2\)。
全体胶子时省下标。记
\[
 D_{aS}=A V_S+d_S,\quad
 D_{bS}=B U_S+d_S,\quad
 H=AB+AV+BU+d.
\]
实际求值将 \(d_S\) 写成模方之和，以免两个近等的实数相减。

固定一支夸克手征。令 \(\widetilde\lambda=(-\bar\lambda_2,\bar\lambda_1)^t\)，则 \(p\cdot\bar\sigma=\widetilde\lambda\widetilde\lambda^\dagger\)。两端旋量可取 \((0,\sqrt A)\) 和 \((-\sqrt B,0)^t\)。两种胶子极化分别以 \(a,b\) 为参考方向。在把每条极化矩阵乘 \(\sqrt{u_i v_i}/\sqrt2\) 之后，可选
\[
 E_i^+=
 \begin{pmatrix} u_i&\bar z_i\\0&0\end{pmatrix},
 \qquad
 E_i^-=
 \begin{pmatrix}0&\bar z_i\\0&v_i\end{pmatrix}.
\]
例如第一式来自 \(\sqrt2\,\lambda_a\lambda_i^\dagger/\sqrt{s_{ai}}\)，第二式来自
\(\sqrt2\,e^{-i\phi_i}\lambda_i\lambda_b^\dagger/\sqrt{s_{bi}}\)。
两者都横向，且 \(E_i^-+(E_i^+)^\dagger=p_i\cdot\sigma\)。在全部插入槽相加后由 Ward 恒等式，后一关系恰使它们代表相反螺旋度。上述相位对平方无影响。

按[费米线全排列](abel5.md)把光子左右的子集分开。另将端点行和列放大到 \(L_\varnothing=(0,A),\ R_\varnothing=(B,0)^t\)，去掉共同负号。令
\[
 M_{aS}=\begin{pmatrix}V_S&-\bar Z_S\\-Z_S&A+U_S\end{pmatrix},
 \qquad M_{bS}=\begin{pmatrix}B+V_S&-\bar Z_S\\-Z_S&U_S\end{pmatrix}.
\]
这两个矩阵来自费米传播子分子的 \(\bar\sigma\) 块。穿过矢量流后中间动量为反夸克及余下胶子的负和，故右递推多一个负号。对非空子集有
\[
 L_S=\sum_{i\in S}L_{S\setminus\{i\}}E_i\,\frac{M_{aS}}{D_{aS}},\qquad
 R_S=-\frac{M_{bS}}{D_{bS}}\sum_{i\in S}E_i R_{S\setminus\{i\}}.
 \tag{1}
\]
这按最靠近流的那条胶子递推，完整枚举每个排列一次。定义流的系数矩阵 \(T_{mn}=\sum_{S}(L_S)_m(R_{\bar S})_n\)，\(\bar S\) 表示补集。[独立递推实现](../src/v20purespin_reference.hpp)供核验使用。

## 二、三个流分量即可给出正定平方

对一组胶子螺旋度，流与极化 \(E\) 的收缩为
\(\sqrt{8/(AB\prod_i u_i v_i)}\sum_{mn}T_{mn}E_{mn}\)，其中共同相位已略去。
以 Pauli 矩阵代入 \(-g_{\mu\nu}\) 得
\[
 {\cal W}=|T_{12}|^2+|T_{21}|^2-2\Re(T_{11}\overline{T}_{22}).
\]
流的度规收缩给 \(2{\cal W}\) 再乘前述因子的平方。总动量对应的 Ward 恒等式为
\[
 (A+U)T_{11}+\bar Z T_{12}+Z T_{21}+(B+V)T_{22}=0 .
\]
据此消去 \(T_{22}\)。置 \(t=T_{11}/(B+V)\)，利用 \(H=(A+U)(B+V)-|Z|^2\) 后得到
\[
 \boxed{\ {\cal W}=|T_{12}+Zt|^2+|T_{21}+\bar Zt|^2+2H|t|^2\ } .
 \tag{2}
\]
这一步没有假设总动量静止。翻转全部胶子螺旋度并取复共轭给出另一支手征的和，所以
\[
 H_4=\frac{32}{AB\prod_i u_i v_i}\sum_{\lambda\in\{+,-\}^3}\mathcal W_\lambda,
 \qquad N=\frac{AB}{6}\sum_\lambda\mathcal W_\lambda .
 \tag{3}
\]

## 三、把八个螺旋度化为两个单项和六个混合项

由于 \(L_\varnothing E_i^+=0,\ E_i^-R_\varnothing=0\)，全负时只需左电流，全正时只需右电流。由 (1) 归纳，
\[
 L_{S,-}=(-Z_S,A+U_S),\qquad
 R_{S,+}=(-1)^{|S|}(B+V_S,-Z_S)^t .
\]
确实，左递推中求和至乘传播子之前得到 \((0,D_{aS})\)，右边对应 \((-1)^{|S|-1}(D_{bS},0)^t\)。两种纯螺旋度的贡献为
\[
 {\cal W}_{+++}=[A(B+V)]^2,\qquad
 {\cal W}_{---}=[B(A+U)]^2 .
\]

当 \(k\) 为负、\(i,j\) 为正时，先计算混合对 \(i^+,k^-\)。令
\[
 p=\sqrt{u_i v_k}\,e^{i\phi_k},\quad q=\sqrt{u_kv_i}\,e^{i\phi_i},
 \quad f=p\,\overline{(p-q)}=u_i v_k-\bar z_i z_k,\quad r=\bar z_i z_k .
\]
实现中先对旋量差 \(p-q\) 取共轭，再与 \(p\) 及 \(-q\) 相乘，同时得到两种方向的 \(f\)。记
\[
 (x_i,y_i)=L_{ik}=\frac{(-z_k f,\ u_k f-A r)}{D_{a,ik}},\qquad
 (\rho_i,\tau_i)^t=R_{ik}=
 \frac{(\overline{v_i f-B r},\ -z_i\bar f)^t}{D_{b,ik}} .
\]
这些量由 (1) 中只有一个非零排列的两体电流得到。交换 \(i,j\) 定义另一对。令
\[
 \begin{aligned}
 P&=x_i u_j+x_j u_i,& Q&=x_i\bar z_j+x_j\bar z_i,\\
 R&=\rho_i u_j+\rho_j u_i+\tau_i\bar z_j+\tau_j\bar z_i
             -\bar z_k(z_i+z_j),&
 S&=-v_k(z_i+z_j).
 \end{aligned}
\]
则 \((P,Q)\) 和 \((R,S)^t\) 是三胶子电流乘最后传播子之前的两组和。将光子两侧的五种非零子集分配相加得
\[
\begin{aligned}
 T_{11}={}&\frac{B(PV-QZ)}{D_a}
 -z_k(B+v_i+v_j)-x_i(B+v_j)-x_j(B+v_i),\\
 T_{12}={}&z_k(z_i+z_j)+x_i z_j+x_j z_i,\\
 T_{21}={}&\frac{B[(A+U)Q-P\bar Z]}{D_a}
 +\frac{A[\bar Z S-(B+V)R]}{D_b}\\
 &+(A+u_k)(B+v_i+v_j)-y_i(B+v_j)-y_j(B+v_i).
\end{aligned}
\]
另一组 \(k^+,i^-,j^-\) 只需把 \(A,B\) 与 \(u,v\) 分别互换，保持 \(z_i\) 不变，并将同一混合对的四个分量按反向槽位的 \((\tau,\rho,y,x)\) 取出。此变换是费米线反向和两个旋量槽位的互换。三个传播子的总符号在平方后消去。每个相点仅需计算六个有序混合对，后面两组各三种选择共享这六个结果。

## 四、严格退化和数值检查

只要其余腿仍是一般位置，单个 \(u_i=0\)、单个 \(v_i=0\) 或同一胶子的 \(u_i=v_i=0\) 可直接代入式 (2) 至 (3)。递推中的单粒子分母 \(Av_i,Bu_i\) 已在符号层约掉。两个未分辨胶子同属一个端点时，某些 \(D_{a,ij}\) 或 \(D_{b,ij}\) 可以同时为零。此时须在给定扇区保留相对尺度再取极限。程序不对这些多重交点任意赋值。

令 \(H_{\rm red}\) 为删去胶子 \(i\) 后的四体 Abelian 自旋和。对单软，\(H_4/H_{\rm red}\sim 4s_{ab}/(s_{ai}s_{bi})=4/(u_i v_i)\)。对 \(v_i\to0\) 且 \(u_i\) 固定，先将 \(A\) 改成 \(A+u_i\) 构造 \(H_{\rm red}\)，置 \(\xi=A/(A+u_i)\)，则
\[
 \frac{H_4}{H_{\rm red}}\sim\frac{2(1+\xi^2)}{(1-\xi)Av_i}.
\]
反夸克共线交换 \(A,B\) 和 \(u_i,v_i\)。若三个胶子的 \(u_i,v_i\) 统一乘 \(\lambda\to0\)，式 (3) 八项各趋于 \((AB)^2\)，给 \(N\to4(AB)^3/3\)。

[可复算记录](../results/v20purespin.json)把各类检查分开保存。

* [有理数实例化](../tests/v20purespin_exact.cpp)把**同一份生产模板**的数值类型换为 GMP 有理数。选择 \(u_i,v_i\) 为正有理平方，\(\cos\phi_i,\sin\phi_i\) 用有理半角参数生成。53 组输入中，紧凑公式、完整子集递推和[原始 300 个图对](../src/abel5.py)逐点精确相等。其中 16 组还与[固定归档的 A345q](../src/pure5_archive.py)在有理数域精确相等。覆盖单软、双软、三软、软与共线重叠、两个胶子同时趋向夸克、纵向 boost、胶子全排列、端点反向。最小一档对选定的分量乘 \(10^{-50}\)。
* 在同一批有理输入上，独立把十进制分子分母转为浮点再运行模板。相对精确值的最大误差在 long double 下为 \(2.26\times10^{-19}\)，double 下为 \(4.66\times10^{-16}\)。这是样例误差。对三组非退化点另用[色序四分量电流](../src/pure5_bg.py)复算，最大相对差小于 \(4.0\times10^{-15}\)。
* [独立极限检验](../tests/v20purespin_check.py)用四体色序电流之和构造 \(H_{\rm red}\)。将选定分量乘 \(10^{-26}\) 后，单软、三软、夸克共线、反夸克共线四种比值对 1 的最大偏离为 \(5.80\times10^{-14}\)。直接代入单软和两个单共线边界时，最大偏离为 \(3.67\times10^{-15}\)。
* 单线程计时用 16000 个形状，八个正分量在 \(10^{-25}\) 到 1 间对数均匀，三次取中位数。本机每形状的子集递推约 24.9 微秒，紧凑公式 long double 约 5.21 微秒、double 约 0.43 微秒。这个批量测试的输入输出均经 double，不能用它测量 long double 的全精度。

## 五、调用

四个输入数组各有三项，\(c_i=\cos\phi_i,\ s_i=\sin\phi_i\)。头文件只依赖标准数学库。

~~~cpp
#include "v20purespin.hpp"
long double N = purespin::tree(A, B, u, v, c, s);
~~~

[批量测试接口](../src/v20purespin.py)接收按 \(A,B,u_0,u_1,u_2,v_0,v_1,v_2,c_0,c_1,c_2,s_0,s_1,s_2\) 排列的行。precision 取 3 和 2 分别为紧凑公式的 long double 和 double，取 1 和 0 则为子集递推。独立精确测试还需要 MinGW g++、GMP、python-flint、NumPy、mpmath 以及原归档 refs/reference/eerad.tar.gz。

~~~powershell
$env:PYTHONPATH="$PWD\build\lib;$PWD\src"
$env:OPENBLAS_NUM_THREADS="1"
python tests/v20purespin_check.py
~~~
