# RR 小角展开的三体簇系数

本节只取 [Mellin 表示](v20mellin.md) 中 RR 切口的三体簇。两个探测腿固定为 0、1。所用变量 \(b=-\epsilon,\ h=1+b,\ \eta=3+2b,\ J=3+4b\)。定义含总归一的 \(X_n\) 和已经反演的 \(A_n\) 为
\[
 \left.G_3 x^\eta(1+x)^{-J}\mathcal Q(x,b)\right|_{m=2}
 \sim\sum_{n\ge1}x^{n+3b}X_n(b),\qquad
 A_n=B(n+3b,J)\,X_n .
\]
这里 \(A_n\) 的下标记径向的整数幂，\(m=2\) 始终不变。\(A_n\) 是 \(\alpha=2-n-2b\) 的 Mellin 留数。对应的开角系数为
\[
 E_{m=2}^{RR}\sim
 \sum_{n\ge1}z^{n-3+2b}Z_n(b),\qquad
 Z_n=\sum_{j=1}^n\frac{(j+2b)_{n-j}}{(n-j)!} A_j .
\]
[系数表](../results/v20rpair.json) 以 Born 截面为分母，耦合为 \(a_s^3=(\alpha_s/(2\pi))^3\)，固定 \(\mu=Q\)。同一张表的 `Q` 字段按 \(p=n-3\) 存储不含 \(G_3\) 和 \((1+x)^{-J}\) 的裸系数
\[
 \mathcal Q_{m=2}(x,b)\sim\sum_{p\ge-2}x^{p+b}Q_p(b),\qquad
 Q_p=G_3^{-1}\sum_{j=1}^{p+3}\binom{J}{p+3-j}X_j.
\]
下文推导给出任意固定整数 \(n\) 的提取法，无须假设交换无限小角级数与积分。小角级数在什么范围收敛是另一个问题。

## 1　保留完整正射线

在 [射线表](../src/v20a3.py) 中选 \(w=1,\ s_{\mathrm{degrees}}=2\)，计入 \(x^\eta\) 后的斜率是 3。630 个分母组中有 276 组含一条、39 组含两条，共 354 条。第三条腿为 2、3、4 的条数分别为 286、61、7。将每条射线独立重标，使第三腿为 2。按二进制掩码记传播子，此时三体簇是 7。射线存在当且仅当有 7，或者同时有 5、6。此条件及重标后的射线方向可以对全表检查。

令 \(d_I\) 为传播子重数，\(v_I\) 为 Schwinger 参数。所有谱项均有 \(\sum d_I-2\) 次边源微分，因此 \(r_i\mapsto \lambda r_i,\ v_I\mapsto v_I/\lambda\) 的齐次次数为零。取
\[
 r_2=X,\quad r_3=s,\quad r_4=1-s,\qquad
 d\log X\,\frac{ds}{s(1-s)} .
\]
把三个观众腿对称地写入权 \((r_2r_3r_4)^h/(r_2+r_3+r_4)^{1+3b}\)。对 \(I\subseteq7\) 设 \(A_I=Xv_I\)，对其它掩码设 \(W_I=L_Iv_I,\ L_I=\sum_{j\in I\cap\{3,4\}}r_j\)。第一种径向变量是 \(X=xu\)。按固定的 \(u,s,A,W\) 在 \(x=0\) 取 Taylor 系数，\(u,A,W\) 均积遍正半轴。

该整面计算可从带一般解析幂的扇区留数得到。将 \(x\) 固定后，所有包含所选射线的锥在该射线的商空间中构成完整扇。对其余射线逐个加上所选射线的倍数，使 \(x\) 坐标为零。它们的投影就是 \(u,s/(1-s),A,W\) 的对数域，\(w=1\) 保证无额外 Jacobian。处理高阶系数时，把沿射线的原参数 \(\tau\) 写成 \(x\) 除以其余参数的单项式，再取同一 Taylor 阶，便得到投影后其余轴的幂偏移。严格地说，先用 \(r_4=1\) 及 \(r_2/x,\ r_3,\ xv_{\rm in},v_{\rm out}\) 取商，再换成上述正变量，这第二步没有 \(x\) 依赖。可乘上 \(\prod r_i^{\delta_i}\)，取 \(\sum\delta_i=0\) 且三值互异。这样同一组不同三体簇的候选极点先分开。第 4 节证明每条整射线自身在 \(\delta_i=0\) 正规。解析延拓中不对单个锥擅自删去重根。

## 2　可复用的 Taylor 分子

记 \(w_{ij}=\sigma_{ij}+\sum_{I\supset ij}v_I\)，归一化十个边变量为
\[
 p=X w_{01},\quad q=X w_{02},\quad r=Xw_{12},\qquad
 a_i=s w_{i3},\quad d_i=(1-s)w_{i4},\quad \zeta=w_{34},
 \quad i=0,1,2 .
\]
在这些变量上，原迹的每个 \(-\partial_{\sigma}\) 变为 \(-\partial\) 乘上对应的归一因子。三类内边分别等于 \(A_7+A_j+X R_j\)，其中 \(j=3,5,6\)，
\(R_j=\sum_{I\supseteq j,\ I\not\subseteq7} W_I/L_I\)。缺失的 \(A_I\) 取零。应先在固定 \(p,q,r\) 展开分母，再用 \(\prod (X R_j\partial_j)^{e_j}/e_j!\) 展开平移，最后代 \(p,q,r=A_7+A_j\)。这样混合掩码含内对的贡献只在实际要求的阶数进入。

令 \(B_i=1+a_i+d_i,\ H=1+\zeta,\ \bar s=1-s\)，定义
\[
 \mathsf M=
 \begin{pmatrix}
 B_2&-a_2&-d_2&q\\
 -Xa_2&s+Xa_2+s\bar s\zeta&-s\bar s\zeta&Xa_0\\
 -Xd_2&-s\bar s\zeta&\bar s+Xd_2+s\bar s\zeta&Xd_0\\
 -r&-a_1&-d_1&p
 \end{pmatrix}.
\]
用左上三阶子式定义 \(D=\det\mathsf M_3/(s\bar s)\)，再设 \(N=\det\mathsf M/(s\bar s)\)。[原高斯核](../src/v16geom.py) 满足
\[
 K=D(B_0+q)(B_1+r)+\frac{x}{X}(1+X)N,
\quad D(0)=HB_2,\quad N(0)=HC,\qquad
 P=B_2(B_0+q)(B_1+r),\quad C=B_2p+qr .
\]
其中 \(K\) 已按 Mellin 变换专门化。记 \(d=\sum_{I\subseteq7}d_I\)，\(m\) 为原迹内边源总次数。最低显式幂 \(n_0=4+m-d\)，故只需取 \(w=n-n_0\) 阶。负 \(w\) 没有贡献。

[直取算法](../src/v20rpair.py) 使用 \(u=X/x,\ y=1/u\)。逐项取
\[
 [X^w](1+X)^{-1-3b}(1+Xy)^{-J}
 D^{2+b}K^{-\eta}
\]
并计入上述三类平移的 \(X\) 幂。把 \(D-D(0)\)、\(K-H(P+y C)\) 的展开次数记为 \(i,\ell\)，抽出 \(y^j\) 后，剩下的非多项式核为
\[
 u^\lambda H^{-g} B_2^\kappa (P+C/u)^{-\alpha},
\quad \lambda=n-3+b-j,\quad
 g=1+b+i+\ell,\quad \kappa=2+b-i,\quad\alpha=3+2b+\ell .
\tag{1}
\]
原始 \(s\bar s\) 的分母幂是 \(i+\ell\)。\(D,N\) 的所有系数都是整数多项式除以 \(s\bar s\)。

[第二种算法](../src/v20rpair_schur.py) 取 \(u=X/[(1+X)x]\)，以 \(q_x=xu\) 记新 Taylor 变量。此时 \(X=q_x/(1-q_x)\)，积分测度与 \(1+X\) 的幂产生因子 \((1-q_x)^{3-n_0+2b}\)。设 \(U=B_2N-DC\)，则 \(U(0)=0\)，且
\[
 D^{2+b}K^{-\eta}
 =D^{-1-b} B_2^\eta\left(P+\frac C u+\frac{U}{Du}\right)^{-\eta}.
\]
先取 \(U^\ell\)，再在 \(D^{-1-b-\ell}\) 上取 \((D-D(0))^{i-\ell}\)。仍用式 (1)，仅将 \(g\) 改为 \(1+b+i\)，将 \(s\bar s\) 分母幂改为 \(i\)。若已有 \(X^m\)，且 \((1+x)^{-J}\) 贡献 \(x^k\)，则 \(j=k+\ell\)，额外系数为
\[
 \frac{(n_0-3+m-2b)_{w-m-k}}{(w-m-k)!}
 \frac{(-1)^k(J)_k}{k!},\qquad m+k\le w .
\]
这里 \(m\) 仅在此式中指已有的 Taylor 次数。两种展开独立给出相同的积分。

## 3　先积掉两种径向尺度，再做 Laplace 对偶

仅有 23 条原始射线同时含掩码 5、6、7。让 \(s_{ij}\) 指物理二粒子不变量，\(F=s_{01}+s_{02}+s_{12}\)。对原迹应用
\[
 \frac{1}{s_{02}s_{12}F^d}
 =\frac{1}{s_{01}}\left[
 \frac1{s_{02}s_{12}F^{d-1}}-\frac1{s_{12}F^d}-\frac1{s_{02}F^d}\right].
\]
这里 \(d=1,2\)，两条单对分母各一次。递推后必要时对换探测腿 0、1，只会出现以下两类。第一类有 7 且没有 6，第二类无 7 且同时有 5、6。仅剩一条横向角分母时正半轴积分无尺度。在处理移位源时要先确定掩码，保持原始分母的 \(\prod_I\Gamma(d_I)^{-1}\)，已精确代数消去的传播子按新重数处理。

记 \(a=\alpha+\lambda\)，则
\[
 \int_0^\infty u^\lambda(P+C/u)^{-\alpha}d\log u
 =\frac{\Gamma(a)\Gamma(-\lambda)}{\Gamma(\alpha)}P^{-a} C^\lambda .
\]
先按乘积法则把源微分分给 Taylor 分子和上式。余下内边微分分给 \(C^\lambda\) 和 \((B_0+q)^{-a}(B_1+r)^{-a}\)。后两项分别收到 \(j_5,j_6\) 次。对 \(C\) 收到的 \(i,j,k\) 次 \(p,q,r\) 微分有
\[
 \partial_p^i\partial_q^j\partial_r^k C^\lambda
 =\sum_{l=0}^{\min(j,k)}\binom jl\binom kl l!\,
 \lambda^{\underline{i+j+k-l}} B_2^i r^{j-l}q^{k-l} C^{\lambda-i-j-k+l}.
\]
展开剩余的边多项式后记 Schwinger 变量的总幂为 \(d'_I\)。令 \(L=\lambda-i-j-k+l,\ w'=L+d'_3\)，则 \(A_3\) 积分给
\[
 \frac{\Gamma(d'_3)\Gamma(-w')}{\Gamma(-L)}
 B_2^{-d'_3}(B_2 A_7+qr)^{w'} .
\]
缺失的掩码 3 对应 \(d'_3=0\)，省去 \(\Gamma(d'_3)\)。定义 \(c=a-\kappa-i+d'_3\)。在第一类中括号分解为 \(A_7(B_2+A_7+A_5)\)。给五个因子
\[
 (B_0+q,\ B_1+r,\ B_2,\ B_2+A_7+A_5,\ H)
 \quad\text{配上幂}\quad
 -(a+j_5,\ a+j_6,\ c,\ -w',\ g)
\]
及五个 Laplace 变量 \(y_0,y_1,y_2,d_\star,y_H\)。硬边余下的每次负源微分分别带来 \(y_0,y_1,y_2+d_\star,y_H\)，其中 2 号腿同时出现在两个因子上。归一化前的 \(s\) 或 \(\bar s\) 因子另外计入。设 \(D_7=d'_7+w'\)，积分 \(A_7,A_5\) 再带来
\[
 \Gamma(D_7)\Gamma(d'_5)
 (y_0+y_1+d_\star)^{-D_7}(y_0+d_\star)^{-d'_5}.
\]
不存在 5 时省去对应的 Gamma。第二类的 \(C\) 剩余因子为 \((A_5 A_6)^{w'}\)，省去 \(d_\star\) 并换上
\[
 \Gamma(d'_5+w')\Gamma(d'_6+w')y_0^{-d'_5-w'}y_1^{-d'_6-w'}.
\]
硬掩码 \(M\) 带来
\[
 \Gamma(d'_M)S_M^{-d'_M},\qquad
 S_M=\sum_{i\in M\cap012}Y_i+\mathbf1_{34\subseteq M}y_H,
 \quad Y=(y_0,y_1,y_2+d_\star).
\]
原因是 \(B_i\) 中 \(W_M\) 的系数要么为 1，要么为 0，与 \(s\) 无关。因而硬角 \(s\) 成为单个 Beta 积分。例如固定通向 3 号观众腿的归一化边 \(s\,w_{i3}\)，每增加一次这种边的幂，必须连同 \(s\) 一起提取。设从所有分子、源和 \(L_I\) 得到 \(s^\rho\bar s^{\bar\rho}\)，加上显式观众测度后即得 \(B(h+\rho,h+\bar\rho)\)。

每个 Laplace 因子的分母配相应的 \(\Gamma\)。将 \(y_1\) 提作整体尺度，尺度积分给 \(\Gamma(G)(1+Y_0+Y_2+y_H)^{-G}\)，其中 \(G\) 是全部 Laplace 变量含对数测度的齐次次数。固定 \(y_1=1\)，下文改记 \(Y_0=A,\ Y_2=V,\ y_H=H',\ d_\star=t\)。消去 Gamma 的整数移位后，第一类的公共因子为
\[
 \frac{\Gamma(1+b)^3\Gamma(1+7b)}
 {\Gamma(1+2b)^3\Gamma(1+3b)\Gamma(1+b)}.
\]
第二类还要乘 \(\Gamma(1-b)\Gamma(1+b)\)。此处保留相同的分子分母因子，便于与实现的 Gamma 列表核对。两者最后都再乘 \(G_3 B(n+3b,J)\)。Gamma 的线性相位与 \(G_3\) 的显式 Euler 常数因子相消。

## 4　重斜率与字母

第一类在开单纯形中 \(y_0,y_1,y_2,d_\star,y_H\) 的扭曲斜率分别为 \(3,3,2,-1,1\)，另有 \((y_0+y_1+d_\star)^{-b}\)。第二类无 \(d_\star\)，斜率为 \(2,2,2,1\)。扭曲乘上的有理函数只涉及正的子集和。对一组变量同时缩小，可能的斜率是组内各斜率之和，若第一类中的整组 \(0,1,d_\star\) 均在其中，再减 1。非空真子集里唯一可能的零斜率为 \(\{d_\star,y_H\}\)。没有任何子集和只含这两项且同时依赖二者。其交角是两个独立坐标面，局部先将其余非零因子 Taylor 展开，所得分母分别为 \(j-b\) 与 \(k+b\)，不需要对二者之和取极点。若还有其它变量同比趋零，则对应更大子集，斜率非零。这也可用只对连通子集作逐次吹起表述。其它 Beta 与 Gamma 的参数为非零斜率或正整数。因而各整面在一般 \(b\) 下没有辅助幂极点，取 \(\delta_i\to0\) 不会生成 \(\log x\)。这一步只涉及把相同射线的各个锥合并之后的积分。

投影后的第一类真积分具有扭曲
\[
 \left[\frac{A^3(H')(V-t)^2}{t(1+A+t)(1+A+V+H')^7}\right]^b ,
 \quad 0<t<V,\quad A,V,H'>0 .
\]
第二类的扭曲是
\[
 \left[\frac{A^2 V^2 H'}{(1+A+V+H')^7}\right]^b .
\]
注意此处 \(H'\) 仅指新的 Laplace 变量，独立于先前的 \(H=1+\zeta\)。任意 Taylor 阶只改变整数幂。依次作如下四步分部。

1. \(t\) 的有理极点在 \(0,V,-A,-1-A\)，端点都已包含。可把两极点的差分解为 \(\{A,1+A,V,A+V,1+A+V,1\}\)。
2. \(H'\) 的极点为 \(0\) 与 \(-S\)，其中 \(S\) 是 \(A,1,V\) 的非空子集和。两个非平凡硬掩码同时出现时，除嵌套差外，按实际掩码仅有 \(A-1\) 及其相反数。可选反向坐标 \(u_H=H'/(1+A+V+H')\) 把最高次的总和分母送到端点 1。[加速实现](../src/v20rpair_h.py) 用
   \(d\log(H'+S)=d\log(S+(1+A+V-S)u_H)-d\log(1-u_H)\) 转回原基。
3. \(V\) 的极点为 \(0,-1,-A,-1-A\)。在 \(A\to0\) 的切向初值中，只需分开 \(V\sim A\) 和 \(V\sim1\)。
4. \(A\) 的字母只有 \(0,-1,1\)。正轴上的 1 来自消元过程里两个同号根相遇。整体在此解析。先给两侧约束同一个有限常数，再作两半轴积分，避免拆分导致伪发散。

[Bare Euler 实现](../src/v20rpair_euler.py) 复用了已有的 [对数微分矩阵](../src/v20rvjet_push.py) 与 [切向输运](../src/v20jpent_seed.py)。每轴取 \(W_i=b\int F(\xi)d\xi/(\xi-r_i)\)。保留全部硬掩码时两条路径的维数分别为 \(1\to3\to21\to84\) 和 \(1\to7\to21\)。矩阵只依赖非整数幂，任意 \(n\) 共用。实际进入终端时的起始值如下。

取 \(V\ll A\ll1\) 后，\(t\) 的基中只剩 \(r_i=V\) 的系数
\[
 -\frac{\Gamma(1-b)\Gamma(1+2b)}{2\Gamma(1+b)}.
\]
对 \(H'\) 的极点 \(-S\)，若 \(S\to1\)，系数为 \(\Gamma(1+b)\Gamma(1+6b)/(6\Gamma(1+7b))\)。若 \(S\to0\)，系数为
\[
 \frac{7\Gamma(1+b)\Gamma(1+6b)}{6\Gamma(1+7b)}
 -\Gamma(1+b)\Gamma(1-b).
\]
第二项来自 \(H'\sim S\)。在固定正 \(b\) 下它乘 \(S^b\) 趋零，取 \(b\) 展开中的切向常数时则必须保留。\(V=0\) 的零特征子空间在真实起始向量中没有分量。初值采用上述两因子乘积，计算 \(V\) 与 \(A\) 的两段输运。四轴或三轴分部各带来一个 \(1/b\)。直接展开中，若分子修正的十个边次数总和为 \(d_N\)，则 \(G=n+3+2i+4\ell-j-d_N+7b\)。由 \(d_N\le 2i+4\ell\) 且 \(j\le n-n_0\) 得 \(G(0)\ge4\)。硬角 Beta 至多有一个极点。第一类另有 \(\Gamma(D_7)\)，第二类的 \(\Gamma(-w')\) 和 \(\Gamma(d'_{5,6}+w')\) 不会同时出极点。故两类 Gamma 整数移位的额外极点阶数上限分别为 2、3，要取有限项时最多需要权六的交错迭代积分。

## 5　验证和复现

在项目根目录的 PowerShell 中执行以下命令。基础路线只需一个计算线程。

```powershell
$env:PYTHONPATH="$PWD\build\lib;$PWD\src"
$env:OPENBLAS_NUM_THREADS="1"
$env:OMP_NUM_THREADS="1"
python tests/v20rpair_rays.py
python src/v20rpair.py 1 2
python src/v20rpair_euler.py 2
python tests/v20rpair_check.py
python tests/v20rpair_diag.py
python tests/v20rpair_sym.py
```

独立 Schur 展开先生成整数移位，随后只在有限权上做有理运算。C++ 实现对整数范围执行检查，指数表和多项式缓冲仅供 \(n\le4\) 使用。直接 Python 提取没有此阶数限制。

```powershell
g++ -O3 -std=c++17 src/v20rpair_shift.cpp -o build/v20rpair_shift.exe
python src/v20rpair_compact.py 2 0 1 2 3 4 6
python src/v20rpair_compact.py 3 0 1 2 3 4 6
python src/v20rpair_sum.py 3
python tests/v20rpair_audit.py
python tests/v20rpair_second.py
```

在 \(n=1\) 时，所有有理权在进入迭代积分前已消去。\(n=2\) 的两种径向取法得到相同的七个色投影。再用独立的 [两圈三体喷注](v20k2.md) 与硬三体树能量矩 \(N=3+4b\) 的乘积除以 8 进行校验，\(b^{-6}\) 到 \(b^0\) 共 49 个比较全为零。此比对只用于验证，未进入系数推导。测试还包括积分可化为 Gamma 商的子集和矩以及三种簇内能量的投影置换。


首个次领幂对应 \(n=3\)，已对所有 354 条原始射线实算。按 \(FFF,FFA,FAA,FFf,FAf,Fff,S\) 顺序，\(b^{-6},b^{-5}\) 全为零，且
\[
 [b^{-4}]Q_0=(0,48,-6,0,0,0,0),\quad
 [b^{-4}]A_3=(0,-1,-1/10,0,0,0,0),\quad
 [b^{-4}]Z_3=(0,2,-1/10,0,0,0,0).
\]
此处 \(A_3\) 仍是三体簇在 \(\alpha=-1-2b\) 的留数。三项差异来自尺度因子、外部角度 Beta 及 \((1-z)^{-n-2b}\) 的展开。在现有数表中 \(n=3\) 以后可继续用相同矩阵求积，Taylor 分子的大小会随 \(n\) 增长。现有表未对更高阶或全角收敛速度作数值估计。

[整射线核验记录](../results/v20rpair_audit.json) 同时保存三体候选和硬分母的逐组统计、七个可分离 Gamma 积分、六次齐次射影坐标置换，以及两条路线对 \(n=3\) 单态颜色的差。单态的两种角核均在 \(b^{-6}\ldots b^0\) 严格相等。[第二阶 Taylor 检验](../results/v20rpair_3_3_cross.json) 再选 \(FFf\)，其中包含 \(n_0=1\) 且 \(w=2\) 的原始组，编译入口含 336 条二阶输入，对照固定 \(X/x\) 和固定 \(X/[(1+X)x]\) 的两种提取，覆盖平方修正。两种角核同样逐阶一致。
