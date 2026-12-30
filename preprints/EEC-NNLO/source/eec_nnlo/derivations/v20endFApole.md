# 含 \(d_{03}^{-1}\) 或 \(d_{23}^{-1}\) 的 012、023、0123 交叉分母

沿用[前一节的原始分组](v20endFAcore.md)，将带极点的一条共同腿记为 \(i=0\) 或 \(2\)，另一条记为 \(j\)。改用 \(x_j=1,\ x_i=x_*,x_1=R,x_3=S\)。以腿 \(i\) 为横向原点，把腿 \(j,1,3\) 的坐标写成 \(A,B,w\)，定义
\[
 A^2=D,\quad B^2=\beta_*,\quad(A-B)^2=\chi,\quad
 (\beta_*,\chi)=
 \begin{cases}(1,E)&i=0,\\(E,1)&i=2.\end{cases}
\]
极点为 \(T_w=w^2\)，其中 \(E=d_{12}\)。三体分母写为
\[
 \mathcal A(x,R)=xD+R\chi+xR\beta_*,\qquad
 \mathcal B=x_*D+S\,[x_* w^2+(w-A)^2].
\]
令 \(P_A=(w-A)^2,P_B=(w-B)^2\)。先拆开
\[
 \frac{P_A^fP_B^l}{T_w}
 =\frac{(P_A-T_w)^f(P_B-T_w)^l}{T_w}
  +\sum_{\substack{0\le i'\le f,\ 0\le j'\le l\\i'+j'>0}}
  (-1)^{i'+j'+1}\binom f{i'}\binom l{j'}T_w^{i'+j'-1}
  P_A^{f-i'}P_B^{l-j'} .
\]
求和部分直接进入无极点程序。剩余分子只含 \(D-2w\cdot A,\beta_*-2w\cdot B\) 的乘积。

## 谐和参数

仍用 \(\lambda\in[0,\infty)\) 作 \(H+\lambda\mathcal B\)，并记 \(r=R/(1+\lambda)\), \(g=1+x_*+r\)。
对 \(T_w^{-1}\) 再用 \(\delta\in[0,\infty)\) 作 \(H+\lambda\mathcal B+\delta S(R/r)g\,T_w\)。令
\[
 \ell=\frac{\delta}{1+\delta},\quad p=\frac{S\ell g}{g+S-S\ell},\quad X=x_*+p,\quad s'=S-p .
\]
则 \(p\in(0,S)\)，配方后均值为 \(s'(A+rB)/(S(g+p))\)，剩余质量是
\[
 \frac Rr \frac{g+S}{g+p}\mathcal A(X,r).
\]
若高斯收缩数为 \(L\)，均值次数为 \(h_0\)，则 \(n=k+2-L\)。令 \(\theta\) 乘 \(\mathcal A(x_*,R)\)，另一个分母乘 \(1-\theta\)，
\(W=\theta x_* R+(1-\theta)Xr\)，作变换
\[
 z=\frac{(1-\theta)Xr}{W}=\frac{t}{1+t},\quad
 \frac1u=\frac{1-z}{x_*}+\frac zX,\quad
 \frac1v=\frac{1-z}R+\frac zr .
\]
分母恰好为 \(W Q\)，
\[
 Q=\beta_*+\frac Dv+\frac\chi u,\qquad
 (1-\theta)^{n-2-b}W^{b-n}\,|d\theta|
 =\frac{(z/(Xr))^{n-2-b}}{x_*RXr}\,dz .
\]
此式避免了两个三体分母的二次判别式。剩余角项为
\(\mathfrak I[D^a E^e Q^{-n}]\)，用 [四分量角递推](v20endFAcore.md) 的相应分支处理。

设 \(P=1+X,\ U=1+a(1+t),\ Z=t+c(1+t)\)。六条正半轴为
\(X,a,y,c,s,t\)，其变换为
\[
 x_*=\frac XU,\quad R=P(1+c)y,\quad r=\frac{Rt}Z,\quad
 s'=Ps,\quad u=\frac X{1+a},\quad v=Py .
\]
包括 \(d\lambda=R|dr|/r^2\) 的雅可比为 \(XP^2(1+c)/(tU^2)\)。
\(L\) 次收缩、\(h_0\) 次均值的项，在配方后带有
\[
 \left(\frac rR\right)^{k+1} S^{-2b-2L-h_0}
 (s')^{b+L-1+h_0}(g+S)^{b-k+L}(g+p)^{k-2b-2L-h_0}.
\]
与 \(S\) 的原始权合并后，它的整数幂最低是 \(m_3=X_3-d_{03}-d_{13}-d_{23}\)。若 \(m_3\ge0\)，
\(S=Xa(1+t)/U+Ps\) 可作有限展开。
令 \(K=Z+(1+c)yt\)，共用的非整数因子为
\[
 \left[\frac{(Xy)^3(1+c)^3(1+t)s(K+sZ)}
 {(1+X)^5 U^2 K^2(1+(1+c)y+s)^8}\right]^b.
\]
以上公式中 \(a,c\) 是独立坐标，\(\beta_*\) 只代表不变量。

## 两个子积分和末两条射线

对 FAf 色，角递推只需 \(X_{\rm ang},Y_D\)。[有理分子](../src/v20endFApoleang.py) 及[两态联络](../src/v20endFApoles.py) 分开构造。固定 \(t,y\)，先算 \(X,a\) 和 \(s,c\) 两条独立支。\(i=0\) 先 \(X\) 后 \(a\)，\(i=2\) 反过来可避免中途出现正实轴上的移动极点。两支通过[有理归约](../src/v20endFApolered.py) 后作张量积，维数取决于是否有额外外部分母。

[倒数第二层](../src/v20endFAvert.py) 把 \(t\) 的高阶极点降为对数核，左右端的广义零模值 \(H_0,H_\infty\) 作为独立块保存。设 \(t\) 的根为 \(r_i(y)\)，\(V_i=b\int F\,d\log(t-r_i)\)。在对 \(y\) 的推前中，移动根项为
\[
 -H_0\,d\log r_i+\sum_{j\ne i}M_j(V_i-V_j)d\log(r_i-r_j).
\]
[末层的稀疏形式](../src/v20endFAhor.py) 使用这个负号，并逐块核对 [Stage](../src/v20stage.py) 的直接推前。
最后[计算有序积分](../src/v20endFAword.py)时，对所需向量求零空间投影与 Drazin 逆。候选零空间指数只用于确定多项式次数，每个实际输入向量都检验 \(M^r(I-MM^D)v=0\)，且 \(M^D\) 的构造本身含 \(M^r\)。稀疏矩阵作用以整数分块计算，分块大小由各行绝对值和确定。用反向的行和正向的列在有序积分中点作精确内积。[端点正则化](../src/v20endFApoleexact.py) 采用 \(y=z/(1-z)\)。全局归一化同前一节，六次射线积分给 \(b^{-6}\)，第二个角给 \(b^{-1}\)。

## 核验与范围

在 \(X=(0,0,0,-1)\) 上乘入并显式约掉 \(\mathcal A\)，得到 \(I=(13,15)\) 的独立对照。两个角极点方向从 \(b^{-2}\) 至 \(b^1\) 分别给出
\[
\begin{aligned}
 \frac1{27b^2}-\frac1{2b}+\frac{9863}{1944}-\frac{17\pi^2}{108}
 +b\left(-\frac{366101}{7776}+\frac{203\zeta_3}{27}+\frac{17\pi^2}{8}\right),\\
 \frac1{36b^2}-\frac{10}{27b}+\frac{9533}{2592}-\frac{17\pi^2}{144}
 +b\left(-\frac{1044359}{31104}+\frac{203\zeta_3}{36}+\frac{85\pi^2}{54}\right).
\end{aligned}
\]
[独立星形积分](../src/v20star.py) 对这两式逐项复现。测试入口有 [高斯分子](../tests/v20endFApoint.py)、[第一种方向的标量核](../tests/v20endFAminimal.py)、[第二种方向](../tests/v20endFAprobe.py)、[稀疏与稠密推前](../tests/v20endFAconsistency.py)、[有理全导数](../tests/v20endFAibp.py)。

本节方法直接处理 \(m_3\ge0,\ J\ne(7)\) 的角极点留数。第 60 组中 \(m_3=-1\) 时，\(1/S\) 不能有限展开。这部分分别用 [FAf 的 126 条归约](v20jetdbl_over.md) 和 [其余三色的 Gram 归约](v20endFAS.md)。第 61 组另见 [J7 处理](v20endFAJ7.md)。\(d_{23}^{-1}\) 支还有 [联合端点补偿](v20endFAres.md)，在加总时处理。
