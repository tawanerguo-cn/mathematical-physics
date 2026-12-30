# 三条角边构成四边形时去掉总质量的分支

[原始降阶](../src/v20cyclecut.py) 将 \(I=(13,15)\) 中角极点为 \(02,13,23\) 的分支和它的未观测腿互换分支拆成多张子表。本节处理其输出中全部 \(15\notin I\) 的行，涵盖 \(I=\varnothing,(13),(13,13)\) 以及外部 \(J=\varnothing,(5),(10),(13)\)。[精确系数](../results/v20jetdbl_leaf.json) 按 `v20cyclecut.keys` 序号和色号记录。系数使用 \(b=-\epsilon\)，含 [喷注归一化](v20k2.md)，**尚未除以全组公共的 \(1-b\)**。在更大的分组中合并其他降阶分支后应统一除一次。

## 外层角积分

沿用 [双三体角分母](v20jetdbl.md) 的 \(x,y,r,s\) 和角测度 \(d\mu\)。设 \(k\) 为 13 的次数，\(D=(a,f,e,g,m)\) 依次表示 \(02,03,12,13,23\) 的角幂，输入均有 \(e\ge0\)。取
\[
 V=v^2,\quad B=(v-e_1)^2,\quad u=\sqrt{V}\,w,\quad
 Z=w^2,\quad Y=(w-\hat v)^2,\qquad e_1^2=1 .
\]
此时 \(d_{02}=VZ,\ d_{23}=VY,\ s_{023}=V D_0\)，其中
\[
 D_0=xs+xrZ+srY .
\]
对 \(d_{12}^e\) 在固定 \(Z,Y,V,B\) 下做方位平均。记 \(L=1+Z-Y,\ K=1+V-B\)，结果为
\[
 \sum_{i=0}^{\lfloor e/2\rfloor}
 \binom e{2i}\frac{(1/2)_i}{(h-1/2)_i}
 \left(1+VZ-\frac{LK}2\right)^{e-2i}
 \left[\frac{(4Z-L^2)(4V-K^2)}4\right]^i .
\]
将任一项写为 \(Z^uY^vV^iB^j\) 乘系数。外层角积分的两个幂为 \(P=h+a+f+m-k+i,\ -l=g+j\)。若 \(l\le0\)，外层为无尺度积分。其余使用
\[
 \int d\mu(v)\,V^P B^{-l}
 =\frac{\Gamma(h)\Gamma(h+P)\Gamma(h-l)\Gamma(l-P-h)}
 {\Gamma(-P)\Gamma(l)\Gamma(2h+P-l)}.
\]

## 内层角积分

写 \(J^k_{a,m}=\int d\mu(w)\, Z^aY^m D_0^{-k}\)。\(k=0\) 时是另一个无质量两点积分。若 \(a,m<0,\ k>0\)，则
\[
 xs\,J^k_{a,m}=J^{k-1}_{a,m}-xr J^k_{a+1,m}-sr J^k_{a,m+1}.
\]
正整数幂同理由 \(D_0=xs+xr Z+srY\) 消去。剩下 \(J_a^k=J_{a,0}^k\) 或交换 \(x,s\) 得到的对称形式。

置 \(A=s(x+r),\,B_0=r(x+s),\,q=sr,\,M=A-q^2/B_0=xs(x+r+s)/(x+s)\)。单极点的直接径向积分给
\[
 J_a^k=(A/B_0)^{h+a}A^{-k}B(h+a,k-h-a)
 {}_2F_1(h+a,k-h-a;h;q^2/(A B_0)).
\]
[计算程序](../src/v20jetdbl_leaf.py) 只需一个不完全 Beta 初值和中心平移后的矩。去掉公共因子 \(\Gamma(1+b)\Gamma(1-b)/b\) 后，
\[
 J_{-1}^1\ \mapsto\ G_Z/A,\qquad J_0^1\ \mapsto\ -P_0/B_0,
\qquad P_0=(M/B_0)^b,\qquad
 G_Z=\left(\frac{x+r}{r}\right)^{2b}bB_{\frac{sr}{(x+s)(x+r)}}(b,b).
\]
对 \(a\ge0\) 平移 \(w\mapsto w+(q/B_0)\hat v\)，每个半径矩 \(j\) 乘
\(B_0^{-h-j}M^{h+j-k}B(h+j,k-h-j)\)。负幂由分部积分
\[
 A(k-1)J_a^k=(k-1-2h-2a)J_a^{k-1}+B_0(k-1)J_{a+1}^k,\qquad k>1,
\]
\[
 a A J_{a-1}^1=B_0(a+2b)J_a^1+2 B_0 M J_a^2,\qquad a<0
\]
逐一消去。另一个方向 \(G_Y\) 由 \(x,s\) 互换得到，纯两点的常数分量为 \(C=\Gamma(1+b)^2/\Gamma(1+2b)\)。

## 能量与验证

积分向量为 \((P_0,G_Z,G_Y,C)\)。例如
\[
 dG_Z=2bG_Z\,d\log[(x+r)/r]+bP_0\,d\log[sr/(x(x+r+s))].
\]
另乘 \([(xyrs)^2/T_e^8]^b\)，有理幂来自 [输入表](../src/v20cyclecut.py) 和上面的移位关系。以 \(s\) 固定作齐次坐标，先积掉 \(y\)，再分别按 \(x,r\) 及 \(r,x\) 计算，最后一轴按 [有符号字母方法](../src/v20last.py) 处理。乘回
\(8e^{-3\gamma_E b}\Gamma(1+2b)\Gamma(1-2b)/(h b^5\Gamma(1+3b))\)，其中两次角积分和三条正半轴各提出一个 \(1/b\)。

执行 `python src/v20jetdbl_leaf.py` 重建 14 组精确结果，两个积分顺序逐项比较。执行 `python tests/v20jetdbl_leaf_check.py` 使用直接的 Gauss 超几何公式核对 72 个径向积分，在 \(b=1/8000\) 时，截断有理级数与直接计算的最大相对差约为 \(5.2\times10^{-28}\)。另外取 \(I=(13)^k\)，分子乘 \(s_{023}^k\)，保留三条角边 \(02,13,23\) 的单极点和能量幂 \(X=(-2,-2,-1,0)\)。对 \(k=0,1,2\) 分别经过完整规约后，都等于直接做两次无质量两点和 Dirichlet 积分的闭式
\[
 \frac{24 e^{-3\gamma_E b}\Gamma(1+b)^2\Gamma(1-2b)}
 {h b^2\Gamma(1+3b)}
 \frac{\Gamma(1+2b)^3\Gamma(2+2b)}{\Gamma(5+8b)}
\]
展开到 \(b^1\) 的值，见[核对表](../results/v20jetdbl_leaf_checks.json)。

