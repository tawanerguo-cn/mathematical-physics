# 四粒子夸克喷注中只有完整质量分母的 FFF、FFA、FAA

这里求 \(K_{3q;4}\) 中不含显式味数因子的三个颜色分量。内部分母掩码只取
\(I=(15)\) 或 \((15,15)\)，保留每一种外部分母 \(J\) 和角边分母组合。约定
\(F=C_F,\ A=C_A,\ b=-\epsilon,\ h=1+b\)，采用 CDR 和
\(\alpha_s/(4\pi)\) 归一化。含三腿质量的项、其它粒子数的喷注和硬匹配另算。

[汇总表](../results/v20jfull.json) 的 powers 从 \(-5\) 到 \(1\)，total.epsilon 是
\(\epsilon\) 系数，total.values 是其数值。各颜色表
[FFF](../results/v20jfull_FFF.json)、[FFA](../results/v20jfull_FFA.json)、
[FAA](../results/v20jfull_FAA.json) 在 rows 内给出分组结果，字段 b 按 \(b\) 的幂编码，省略零项。
每组带有原始行的索引、记录数和可重算的 SHA-256。

|颜色|分组|记录| \([\epsilon^{-4}]\) | \([\epsilon^{-3}]\) | \([\epsilon^0]\) | \([\epsilon^1]\) |
|---|---:|---:|---:|---:|---:|---:|
|FFF|91|2321|0|11/9|557.2361162950|2367.1571721268|
|FFA|98|4911|47/6|95.9405274652|20348.3422519470|106521.8853873692|
|FAA|92|4231|−4|−49.7130696007|−12814.4138516056|−75310.9549200565|

共 281 组、11463 条记录。三色 \(\epsilon^{-5}\) 系数均为零。表中小数是精确式的舍入值。

## 归一化与射线积分

沿用[固定角测度](v20k2.md)和[高斯变换](v20jetF.md)。记
\(D_{ij}=|p_i-p_j|^2,\ D_{01}=1,\ Q=\sum_{i<j}x_ix_jD_{ij}\)，
角边下标 \(0,1,2,3,4\) 依次指 \(02,03,12,13,23\)。原始行写作
\[
 v b^\ell\,\mathbf x^X Q^{-n}
 \prod_{i<j,\ ij\ne 01}D_{ij}^{m_{ij}} \prod_{j\in J}x_j^{-1},
 \qquad x_j=\sum_{i\in j}x_i,\qquad n=|I|.
\]
下文的 \(x_j\) 在位掩码乘积中表示和，在单腿下标中表示能量分数。
固定 \(D_{01}\) 的投影测度为
\(8e^{-3\gamma_E b}x_0x_1\prod_i x_i^{1+2b}/[h\Gamma(h)]\)
乘两个归一到 \(\pi^h\) 的横向积分。在正射线上去掉单纯形约束时额外乘
\(S^{-5-8b}, S=\sum x_i\)。

高斯表示把测量边提升为 \(D_{01}^{d-3b}\)，其中
\(d=n-3-\sum m_{ij}\)。给负角边引入 Schwinger 参数
\(\lambda_{ij}\)。在[非缩放参数表示](../src/v20jfull.py)中使用
\[
 M=\operatorname{diag}x+\sum\lambda_{ij}
 (\mathbf e_i-\mathbf e_j)(\mathbf e_i-\mathbf e_j)^T,\qquad
 F_M=\det M,\qquad U_M=\det M_{0=1}.
\]
最后一个行列式在合并两个测量点后取值。正幂角边通过
\(-\partial_{\lambda_{ij}}\) 生成，随后把相应参数置零。去掉公共 Gamma 比后，被微分的核为
\[
 U_M^{d-3b}F_M^{-1-d+2b}
 \,S^{-4-n-7b}\prod_i x_i^{X_i+1+[i<2]+2b}
 \prod_{j\in J}x_j^{-1}
 \prod_{m_e<0}\frac{\lambda_e^{-1-m_e}}{\Gamma(-m_e)} .
\]
合并矩阵与角矩各自的 \(b\) 依赖由 [gamma](../src/v20jetsch.py) 和
[normalise](../src/v20raycalc.py) 保留。所有原始 \(n=1,2\) 均满足 \(\Gamma(n)=1\)。

对只含树的部分可先按[逐叶条件平均](../src/v20star.py)处理。若射线有两个无 \(b\) 权的线性因子
\(g=f+w\)，可用 \(1/(fg)=(1/f-1/g)/w\) 递推，直至各项的分母集合可分别线性积分。
[二边求解器](../src/v20jfull_split.py)还利用对称置换和同组不同颜色的精确比例。
每层保留对数联络与端点有限部，最后出现的有符号字母由[末射线公式](../src/v20last.py)
计算。为降低开销，[倒数第二层递推](../src/v20jfull_late.py)在每个极点阶按最后一个变量通分。
这一过程只用有理运算。精确表未使用数值拟合。

## 三角与一片叶

交换两条测量腿和两条未测量腿，可将不含 23 边的三负边图写成
\(03,12,13\)。将 \(M\) 对两条未测腿取 Schur 补。量测点的两项有效质量记作
\(X,Y\)，定标 \(X+Y=1\)。下面用小写 \(x,y,r_0,s_0\) 表示四条原始能量。
一套正坐标给出
\[
 X=\frac{z}{1+z},\quad
 L=X\frac{t}{1+t},\quad M_3=Y\frac{u}{1+u},\quad
 L_2=\frac{Y q}{(1+u)(1+q)},
\]
\[
 x=X-L,\quad y=Y-M_3-L_2,\quad r_0=v+L_2,\quad
 s_0=w+L+M_3,\quad S=1+v+w .
\]
对应的传递参数为
\(\lambda_{12}=r_0 L_2/v,\ \lambda_{03}=s_0 L/w,\ \lambda_{13}=s_0 M_3/w\)。
测量边的有效行列式和公共 \(b\) 权为
\[
 \Delta=XY\left(1+\frac{tu}{w(1+t)(1+u)}\right),\qquad
 [(xy\Delta)^2vw/S^7]^b .
\]
给定 \(p_0,p_1\) 后，\(r_0p_2,s_0p_3\) 的条件均值分别为
\(L_2p_1,Lp_0+M_3p_1\)，各分量的方差为 \(v/2,w/2\)，噪声彼此独立。
[精度矩阵单纯形](../src/v20jfull_triangle.py)用这些均值和协方差处理所有正幂。
含外部交叉分母 \(x+r_0\) 时，也可只处理 12 叶，在其父节点上取转移量与总质量的比例，
如[混合坐标](../src/v20jfull_ratio.py)所示。

## 四条负边 \(02,03,12,13\)

在分子逐次使用
\[
 r_0s_0D_{23}=Q-xy-\sum_{ij\in\{02,03,12,13\}}x_ix_j D_{ij}.
\]
最后四项各消去一条边，回到上节。没有 \(Q\) 分母的项只剩两个独立的欧氏泡。
单泡积分为 \(B=\Gamma(1-b)\Gamma(b)^2/\Gamma(2b)\)。
测量点取 \(0,\hat e\) 时，泡的一阶矩为 \(\hat e B/2\)，平方矩为无尺度积分，故插入
\(D_{23}\) 后的两个泡给 \(-B^2/2\)。单纯形上的能量积分是 Dirichlet 积分。
若外部还有 \(1/(x+r_0)\)，额外乘
\((\sum a_i-1)/(a_0+a_2-1)\)，其中 \(a_i=X_i+2+[i<2]+2b\)。

余下四边项对 \(x,y\) 和 \(r_0,s_0\) 各自对称化。FFF 中，\(n=1\) 和 \(n=2\)
的原组分别只剩
\[
 b^2-1,\qquad (1+b)^2(b^2-4b+6)/2
\]
乘同一个标量主积分。其能量因子为 \(S/(r_0s_0)^2\)，质量因子为 \(Q^{-1}\)。
[代数消元](../src/v20jfull_box.py)在多项式环中检查整除。

为求这个主积分，设两条未测腿的双向转移分别为 \(X t_i,Y u_i\)，
\(t_2+t_3<1,\ u_2+u_3<1\)，再令各自的自由质量 \(w_i=t_i/a_i\)。此时
\[
 S=1+t_2/a_2+t_3/a_3,\qquad \Delta=XY(1+a_2u_2+a_3u_3).
\]
固定 \(a_2,a_3\) 后两组单纯形变量分离。在 \(a_2>a_3\) 上令
\(a_2=c(1+z),a_3=c\)，另一区域由对称性乘二。用
\((t_2,t_3)=(p,q)/(1+p+q),\ (u_2,u_3)=(u,v)/(1+u+v)\)，
则非平凡多项式只有两个单纯形分母、\(1+z\) 和
\[
 c(1+z)(1+p+q)+p+(1+z)q,\qquad 1+u+v+c(1+z)u+cv.
\]
按 \(X/(1-X),q,u,p,v,z,c\) 的次序积分即可闭合。

[独立检验](../results/v20jfull_identity.json)从能量指数 \((-2,-1,-1,-1)\)
的泡乘积出发插入 \(Q/Q\)。检验时直接取双三角条件高斯的 \(D_{23}\) 矩，另算四个三角项。
两者之和严格还原了
\[
 \frac4{3b^2}-\frac{188}{9b}
 +\frac{6004}{27}-\frac{17\pi^2}{3}
 + b\left(-\frac{165212}{81}+220\zeta_3+\frac{799\pi^2}{9}\right).
\]
这同时检验两个泡、双单纯形、低阶三角和整体归一化。

## 四环 \(01,02,23,31\)

令 \(p=(0,3,4)\)。另一种排列 \(p=(1,2,4)\) 由交换未测量标签得到。下面记
\(X=z/(1+z),Y=1/(1+z), T=1+t,B=1+d,A=1+a,V=1+\rho,L=a+A\rho\)，
自由变量全部为正。这里 \(d\) 是坐标，测量指数的整数部改记 \(d_0\)。
四环坐标可从[原四环变换](../src/v20cycle.py)里的
\(\widehat a=AT-1,\ \widehat t=tA/a,\ \widehat r=A\rho/a,\ \widehat d=d\) 得到。
[实现](../src/v20jfull_cycle.py)使用
\[
 \begin{array}{ll}
 c_0=X(1+aV)/(AVT),& c_1=Y/(AVB),\\
 k_0=X\rho/T,& k_1=YL/B,
 \end{array}
 \qquad
 \begin{array}{ll}
 x=Xt/T,& y=Yd/B,\\
 r_0=c_0+c_1+s/V,&
 \sigma=AVs_0=k_0+k_1+A\rho s.
 \end{array}
\]
于是 \(S=1+s\)，
\[
 \Delta=\frac{XY(1+sATB)}{ATBs},\qquad
 \lambda_{02}=\frac{r_0 XV}{Ts},\quad
 \lambda_{13}=\frac{\sigma Y}{BA\rho s},\quad
 \lambda_{23}=\frac{r_0\sigma}{saAV}.
\]
在 \(p_0,p_1\) 固定时，\(r_0p_2,\sigma p_3\) 的条件均值矩阵是上面的
\((c_i),(k_i)\)。两倍单分量协方差为
\[
 \begin{pmatrix}
 s(A+a\rho)/(AV^2) & \rho s/V\\
 \rho s/V & LA\rho s
 \end{pmatrix}.
\]
取 \(p_0=\xi+Y D,\ p_1=\xi-XD\)，\(\xi\) 的各分量独立且方差 \(1/2\)，
\(\langle |D|^{2m}\rangle=(1+d_0-2b)_m/\Delta^m\)。
直接从未约化矩阵反求的 Schur 补、Jacobian、条件协方差和调节因子，
在[四套有理参数](../results/v20jfull_geometry.json)上全部与上式恒等。

四环用到的两种分子处理可以彼此检验。

* [角边差](../src/v20jfull_linear.py)把 \(D_{12}\) 写成
  \(D_{02}+(D_{12}-D_{02})\)，同样拆开 \(D_{03}\)。
  至少消去一个分母的项回到树。令 \(\widehat R=D_{12}-D_{02}\)，
  \(\widehat H=D_{03}-D_{13}\)。余下的 \(r_0\widehat R,\sigma\widehat H\)
  分别对两条未测腿线性，给定 \(D\) 后均值为
  \((c_0-c_1-(Y-X)s/V,\ k_1-k_0+(Y-X)A\rho s)|D|^2\)。
  协方差矩阵等于上式对第二行列同时变号，再加
  \((s/V,-A\rho s)^{\otimes 2}\)，整体乘 \(2|D|^2\)。
  \(J=(12)\) 只需二次矩，所有入射边界均有维数调节。
* [径向分部积分](../src/v20jfull_face.py)先把 \(p_2^2,p_3^2\) 的幂转成对
  \(r_0,s_0\) 的导数，然后移到能量因子。此法会在 \(s\to0\) 出现不随 \(b\) 改变的幂。
  从原始 Schwinger 积分引入
  \[
    \left(\frac{y\lambda_{23}}{\lambda_{02}\lambda_{13}}\right)^\delta
    =(s f)^\delta,\qquad
    f=\frac{d(1+z)T\rho}{za V^2}.
  \]
  原变量中它与 \(r_0,s_0\) 无关，变换后 \(f\) 与 \(s\) 无关。把其余核在 \(s=0\)
  取 \(s^{-1}\) 系数 \(R\)，含 \(s^{-2}\) 项时需要连同一次 Taylor 系数一起计算。
  全体分区的 \(1/\delta\) 项严格相消，有限修正为 \(\int R\log f\)。
  用二阶幂零联络直接积分 \(b\log f\)，末尾除回 \(b\)。
  把 \(y\) 改为 \(x\)，两个原组至 \(\epsilon^1\) 逐项相等。

\(J=(13)\) 的 27 行 FFF 已经用[两套角处理](../results/v20jfull_linear_check.json)
逐项比较。含 \(J=(12,13)\) 时先拆
\(1/[(r_0+s_0)(x+r_0+s_0)]=[1/(r_0+s_0)-1/(x+r_0+s_0)]/x\)。
两分支分别并入 \(J=(12),(13)\) 的算法。\(J=(12)\) 和 \(J=(3)\)
按 \(T>B\) 与 \(B>T\) 两区积分。前一区域取 \(B=(1+v)/v,\ T=B(1+u)\)，
另一区域交换 \(B,T\)。末变量只需 \(0,-1,-1/2\)。

## 用能量分部积分消去 \(J=(5)\)

对 \(x+r_0\) 这个外部分母，在固定角的投影积分中作用
\(D=x\partial_x+r_0\partial_{r_0}\)。有 \(D S=x+r_0\)，
\(D Q=Q+xr_0 D_{02}-ys_0D_{13}\)。记原行的积分为 \(K\)，则
\[
 (3+X_0+X_2+4b)K=(5+8b)K_S+K_{02}-K_{13}.
\]
\(K_S\) 中把 \(1/(x+r_0)\) 换成 \(1/S\)；
\(K_{02}\) 和 \(K_{13}\) 分别多乘 \(xr_0D_{02}/Q\) 或 \(ys_0D_{13}/Q\)。
原组有 \(3+X_0+X_2=2\) 或 3，此步没有额外的 \(b=0\) 极点。
[计算程序](../src/v20jfull_energy.py)对两张新森林和一张没有外部能量和的四环分别求值。
另用不含 23 线的一张图在积分后检查同一个关系，所得两侧[逐阶相等](../results/v20jfull_geometry.json)。

## 复核

[射线审计](../results/v20jfull_audit.json)按原始输入的 Newton 多面体取扇的射线。
对两边以下与三角加叶图，共 257 组、10059 条记录，直接积分的 250 个表中没有
由 \(b\) 漏调节的非正端点次数。通过颜色线性关系得到的组按精确有理行向量复查。
另选两组树和两组三角图换坐标逐阶比较。四环和四负边的独立检验见上文。
最终验收程序逐组核对原始记录数、输入哈希、颜色线性组合、各分区的调节极点相消、
四边降阶项求和以及 \(b\) 与 \(\epsilon\) 的符号。结果只覆盖文首的两类质量分母。

从本专题的根目录启动 PowerShell，可用以下命令先校验归档，再按需重算。
校验读取原始行与各个中间表。重算把独立输出放在 build/v20jfull_rebuild，
保留已完成分组供中断后继续，最后比较三种颜色的 Laurent 系数。

```powershell
$env:PYTHONPATH="$PWD\build\lib;$PWD\src"
$env:OPENBLAS_NUM_THREADS=1
$env:OMP_NUM_THREADS=1
$env:PYTHONUTF8=1
python tests/v20jfull_check.py
python src/v20jfull_rebuild.py
```
