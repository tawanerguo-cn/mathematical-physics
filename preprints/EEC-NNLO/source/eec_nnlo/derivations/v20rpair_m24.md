# 单一硬掩码 24 的全阶闭式

本节给出[三体簇公式](v20rpair_faces.md)中一组真实原迹的闭式。先做分母约消，选择唯一剩余硬掩码为 24 的项。此处 24 代表两个未测的外部观众腿 3、4。内分母有三类支撑，分别是 7、5 与 7、5 与 6，允许另有 3。保持两个测量腿及观众腿的互换对称性以后，还剩 \(FFF\) 的 18 项、\(FFA\) 的 40 项和 \(FFf\) 的 19 项。每项都满足 \(d_{24}=1,\ n_0=2\)，且只有一次硬边源微分。没有内边平移。其余颜色在这一子集上为零。

## 消去硬角和所有 Schwinger 参数

令 \(P\) 为拆去 \((1+x)^{-J}\) 后的整数阶，\(\ell=P-3+b,\ a=P+3b\)。以下 \(p,q,r\) 表示归一的三条内边。记 \(F=1+q,\ G=1+r,\ H=1+W_{24},\ C=p+qr\)。在唯一硬源微分以后，行列式的无源值为 \(D=H,\ N=HC\)，且 \(T=FG\)。按硬边 \(i3\) 或 \(i4\) 的内端 \(i\) 区分。交换 3、4 后只需 \(i3\)。
 
从式 (1) 的前一步，即仍保留 \(A_3\) 的形式出发。外提
\[
  \frac{G_3\,B(2+b,1+b)}{b\,\Gamma(3+2b)}
   \Gamma(a)\,(1+X)^{P-4-2b} F^{-a}G^{-a}.
\]
此处 \(1/b=\int_0^\infty H^{-1-b}dW_{24}\)。内源微分之前的余项为
\[
 \begin{array}{c|l}
 i&\text{余项}\\\hline
 0& a F^{-1}\Gamma(-\ell) C^\ell\\
 1& a G^{-1}\Gamma(-\ell) C^\ell\\
 2& (P-2+2b+X(1+2b))\Gamma(-\ell) C^\ell
             +p\,\Gamma(1-\ell) C^{\ell-1}.
 \end{array}
\]
最后一行可直接由 \(\partial_{a_2}D=H+X(1/s+W_{24})\) 与
\(\partial_{a_2}N=pH+XC(1/s+W_{24})\) 得到。\(X\) 项在两次积分前的额外因子为 \((1+b)(1/s+W_{24})/H\)。用 \(B(1+b,1+b)=2B(2+b,1+b)\) 即得上式。于是只需两个 \(X\) 系数
\[
 [X^{P-2-r}](1+X)^{P-4-2b}
 =
 \frac{\Gamma(P-3-2b)}{\Gamma(P-1-r)\Gamma(r-1-2b)},\qquad r=0,1 .
\]
在 \(P=2,r=1\) 时按 \(1/\Gamma(0)=0\) 理解。

内边微分后，把每项多出的 \(p,q,r\) 整数幂展成 \(A_3,A_5,A_6,A_7\) 的单项式。记 \(D_i\) 是这些幂加原始分母重数。积分 \(A_3\) 时，每一项的 \(\Gamma(-\lambda) C^\lambda\) 变成
\(\Gamma(D_3)\Gamma(-w)(C|_{A_3=0})^w\)，\(w=\lambda+D_3\)。若没有 \(A_3\)，直接取 \(w=\lambda\)，略去 \(\Gamma(D_3)\)。令 \(g_0,g_1\) 为 \(F,G\) 的分母幂，均为 \(P+3b\) 加整数，\(w\) 为 \(P+b\) 加整数。若有 7，则 \(C|_{A_3=0}=A_7(1+A_5+A_7)\)。先后积分 5、7 得
\[
  \frac{\Gamma(D_5)\Gamma(g_0-w-D_5)}{\Gamma(g_0-w)}
  \frac{\Gamma(D_7+w)\Gamma(R-D_7-w)}{\Gamma(R)},
  \qquad R=g_0+g_1-w-D_5 .
\]
若没有 5，则第一因子置 1。若没有 7，则 \(C|_{A_3=0}=A_5A_6\)，两个独立的积分给出
\[
  \frac{\Gamma(D_5+w)\Gamma(g_0-D_5-w)}{\Gamma(g_0)}
  \frac{\Gamma(D_6+w)\Gamma(g_1-D_6-w)}{\Gamma(g_1)}.
\]
所有项均保留原来的 \(1/\prod\Gamma(d_i)\)。

## 两个通用序列

写 \(\widehat\Gamma(m+y)=e^{\gamma_E y}\Gamma(m+y)\)，即只除去统一的欧拉常数。对 \(\Gamma(-w)\) 用反射公式，余下整数位移全部作升阶乘。取 \(j=3\) 表示有 7，\(j=1\) 表示没有 7。定义
\[
 L_j(P,b)=
 \frac{\widehat\Gamma(P-2b)\widehat\Gamma(P+jb)}
      {\Gamma(P)\widehat\Gamma(P+(j+2)b)},\qquad
 M_j(b)=
 \frac{\widehat\Gamma(1+b)^2\widehat\Gamma(1-b)}
      {\widehat\Gamma(1+2b)\widehat\Gamma(1-2b)}
 \left(\frac{\widehat\Gamma(1+2b)^2}
             {\widehat\Gamma(1+4b)}\right)^{[j=1]}.
\]
对全部 \(P\ge2\)，每色的结果可写成
\[
 U_{P,c}^{24}=(-1)^P\sum_{j=1,3} R_{cj}(P,b) M_j(b) L_j(P,b),
 \qquad R_{cj}\in\mathbb Q(P,b).
\]
这里 \(P=2,3\) 也先保持 \(b\) 一般再取极限。每个序列只需
\[
 \frac{L_j(P+1,b)}{L_j(P,b)}
 =\frac{(P-2b)(P+jb)}{P(P+(j+2)b)} .
\]
所以未乘 \(R_{cj}\) 的母函数是
\[
 \sum_{P\ge2}(-u)^P L_j(P,b)=
  -uL_j(1,b)
  \left[{}_2F_1(1-2b,1+jb;1+(j+2)b;-u)-1\right].
\]
\(R_{cj}\) 的多项式部分可用 \(u\partial_u\) 作用，简单逆因子 \(1/(P+\lambda)\) 由 \(\int_0^1 t^{\lambda-1}f(ut)\,dt\) 给出，可先删去有限个初值再延拓。各阶 \(b\) 系数也可直接由
\[
 \log\frac{L_j(P,b)}{L_j(1,b)}
 =\sum_{m\ge1}\frac{(-1)^{m-1}b^m}{m}
 \big((-2)^m+j^m-(j+2)^m\big) H^{(m)}_{P-1}
\]
生成。最后仍需作公共的外尺度卷积和 Mellin 反演，才能得到物理 \(z\) 系数。

## 对双极的显式贡献

[全阶系数程序](../src/v20rpair_m24.py)将全部整数位移加总，得到 \(R_{cj}\) 的因式分解。所有可能在 \(b=0\) 产生额外极点的含 \(P\) 分母都在
\[
 (P-1-2b)(P-2-2b)(P-3-2b)(P-2+b)(P-1+b)(P+5b)_3
\]
之中。与 \(P\) 无关的分母至多有一次 \(b\)。因此 \(P\ge4\) 时这里只剩至多单极。记方括号内依次为 \(b^{-3},b^{-2}\) 系数，则
\[
\begin{array}{c|cc}
c&U_2^{24}&U_3^{24}\\\hline
 FFF&(0,-5/24)&(0,-7/24)\\
 FFA&(1/2,-7/3)&(0,1/2)\\
 FFf&(0,1/4)&(0,-7/12)
\end{array}
\]
其余各色为零。

把 \((1+x)^{-J}\) 及 Mellin 反演的两层变换合并。令 \(K_{NP}\) 是 \(U_P\) 在 \(Z_N\) 中的系数。直接由 Beta 积分及 Gauss 的 Euler 变换得到
\[
 \sum_{N\ge P} z^N K_{NP}(b)=
 B(P+3b,3+4b)\, z^P(1-z)^b
 {}_2F_1(P+3b,P+3b;P+3+7b;z).
\]
对全部 \(N\ge2\)，令
\[
 K=K_{N2}(0)=\frac{2(N-1)}{N(N+1)(N+2)},\qquad
 L=K_{N3}(0)=\frac{N-2}{2}K,\quad H_j=\sum_{k=1}^j\frac1k .
\]
在 \(N=2\) 时约定 \(L=0\)。由 \((1-z)^b\) 的一阶卷积及 \(K_{M2}(0)=-1/M+4/(M+1)-3/(M+2)\)，有
\[
 V=K_{N2}'(0)=
 K(6H_{N-1}-3+4H_2-7H_{N+2})
 -\sum_{i=0}^2 \frac{c_i}{N+i}
  \big(H_{N-1+i}-H_{i+1}+H_{N-2}\big),
 \qquad(c_0,c_1,c_2)=(-1,4,-3).
\]
于是这三组支撑对全部 \(z^{N-3+2b}\) 的贡献为
\[
 \begin{aligned}
 [b^{-3}]Z_{N,FFA}^{24}&=K/2,\\
 [b^{-2}]Z_{N,FFF}^{24}&=-(5K+7L)/24,\\
 [b^{-2}]Z_{N,FFA}^{24}&=-7K/3+L/2+V/2,\\
 [b^{-2}]Z_{N,FFf}^{24}&=K/4-7L/12 .
 \end{aligned}
\]
这一结果只计硬掩码为 24 的原迹子集，单独使用时不满足完整的机制间消极点关系。


[因式分解表](../results/v20rpair_m24.json)按颜色编号 \(0,1,3\) 及 \(j=1,3\) 存储 \(R_{cj}\)。[复算程序](../src/v20rpair_m24.py)另用原 Schur 补的整数程序逐组抽取 \(N=2,3,4,5\) 的 Mellin 留数，在两图、三色和 \(b^{-6}\) 至 \(b^{-2}\) 上作了 120 条精确比较。再用三角变换形成 \(Z_N\)，逐项核验了以上调和和表达式。[日志](../results/v20rpair_m24.log)含实际运行输出。
