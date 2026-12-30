# 纯 Abelian \(qgg\) 三共线簇的四维调节矩

单个夸克母端，包含两个胶子的 \(1/2!\)。以 \(x,y,z\) 为簇内夸克和两胶子的光锥分数，
以 \(a,b,c\) 为 \(qg_1,qg_2,g_1g_2\) 内边除以簇质量平方所得的比，各组三数之和为 1。
外部质量积分是 \(\int_0^1 s^{2\nu-1}ds=1/(2\nu)\)。[结果](../results/v20puretri.json)为
\[
 \boxed{\mathcal T_q=\frac1{2\nu}\int dy\,dz\,
 \left\langle P_{qgg}^{\rm ab}\left(\frac{abyz}{x^2}\right)^\nu\right\rangle
 =\frac2{\nu^4}-\frac3{\nu^3}+\frac{27}{8\nu^2}
 +\frac{2\zeta(3)-37/16}{\nu}+\frac{43}{16}-9\zeta(3)+O(\nu)}.
\]
该项仍含单共线、软等重叠，未包括同味交换。

## 带标号的纯色核

[提取代码](../src/v20puretri_kernel.py) 只读取 [Abelian 五体迹](abel5.md)，
把旧 \(q,\bar q,g_1,g_2,g_3\) 移到新槽位 \(0,3,1,2,4\)。
总因子 \(3/(4\cdot192)=1/256\)，其中 3 个选择对应留在簇外的胶子。
对构成簇的三个槽位应用 [v9 的齐次提取](v9triple.md)，
逐项约分并乘回硬三体树作多项式恒等检验。令 \(L=x+y,\ M=x+z\)，得到
\[
 2abyzP_{qgg}^{\rm ab}=x(1+x^2)+a(xL+M^3)+b(xM+L^3)-yz(a^2+b^2).
\]

## 二重分数积分降为单变量

按 v9 的两个秩 2 投影，令 \(r=yz/(LM)\)，有
\[
 \langle a^j b^k\rangle=L^jM^k
 \frac{\Gamma(1+j)\Gamma(1+k)}{\Gamma(2+j+k)}
 {}_2F_1(-j,-k;1;r).
\]
取 \(t=y/L,\ u=z/M\)，故 \(r=tu,\ h=1-r,\ L=(1-u)/h,\
 M=(1-t)/h,\ x=(1-t)(1-u)/h\)，Jacobian 为 \((1-t)(1-u)/h^3\)。
令 \(F_i={}_2F_1(\nu+i,\nu;1;r)\)。
对 \(j=\nu+i-1,\ k=\nu-1\) 的 Gauss 函数用 Euler 变换，提出
\(h^{2\nu+i-1}\)。正方形上的非整数幂约为 \(r^{\nu-1}\)。
交换 \(t,u\) 合并两个标号，再固定 \(r\) 积 \(dt/t\)，得到
\[
 \mathcal T_q=\frac{\mathrm B(\nu,\nu)}{4\nu}\int_0^1 r^{\nu-1}
 \left[\left(\frac{K_0}h+\frac{K_2}{h^3}\right)F_0+
 K_1\left(\frac1{h^2}+\frac1{h^3}\right)F_1
 -\frac{1+\nu}{1+2\nu}\frac{rK_1}{h^2}F_2\right]dr,
\]
\[
 K_0=-\ln r,\quad K_1=-\ln r-\tfrac32+2r-r^2/2,\quad
 K_2=-(1+4r+r^2)\ln r-3(1-r^2).
\]
它们依次为 \(1,(1-t)^2,(1-t)^2(1-r/t)^2\) 的 \(dt/t\) 积分。
在 \(h\to0\) 端，三者分别为 \(O(h),O(h^3),O(h^5)\)，故在
\(|\nu|\) 充分小时各系数均可积。在 \(r=0\) 整体减去 \(-4\ln r-6\)，
此项精确给出 \(4/\nu^2-6/\nu\)。余式在原点为 \(O(r\ln r)\)。

令 \(Y=\ln h,\ D=\operatorname{Li}_2(r)\)。由高斯级数及
\(F_{i+1}=F_i+rF_i'/(\nu+i)\)，得到
\[
 \begin{aligned}
 F_0&=1+\nu^2D+O(\nu^3),\\
 F_1&=1-\nu Y+\nu^2(D+Y^2)+O(\nu^3),\\
 F_2&=1+\nu(-Y+r/h)+\nu^2[D+Y^2-Y-(2Y+1)r/h]+O(\nu^3).
 \end{aligned}
\]
[代码](../src/v20puretri.py) 对余式使用 [HPL 矩递推](v20edgeB2.md)。
未乘 Beta 前，积分在 \(\nu^{0,1,2}\) 的系数依次为
\[
 \frac{2\pi^2}3+\frac{27}4,\quad
 -\pi^2-4\zeta(3)-\frac{37}8,\quad
 -6\zeta(3)+\frac{43}8+\frac{9\pi^2}8+\frac{19\pi^4}{90}.
\]
乘 \(\Gamma(1+\nu)^2/[2\nu^2\Gamma(1+2\nu)]\) 即得框内式。

## 独立检验

[球面测试](../tests/v20puretri_test.py) 在三组分数和四个整数幂上直接积两投影，
12 个矩的最大相对差 \(6.67\times10^{-16}\)。
[另一顺序](../src/v20puretri_check.py) 保留原始 Gauss 参数与两个胶子标号，
不进行 Euler 变换或固定 \(r\) 降维。正方形上两轴的值都是 \(4-4t+2t^2\)。
减去两轴并加回原点，解析补回 \(4/\nu^2-8/[\nu(1+\nu)]+4/[\nu(2+\nu)]\)。
剩余正方形依 \(t\le u\) 对折并用 \(t=1-p,u=1-pq\) 求积。
两套步长均在六个正调节值 \(\nu=10^{-9},\dots,6\times10^{-9}\) 求出
\(\nu^4\mathcal T_q\)，从样本独立恢复前五项。[较细网格](../results/v20puretri_check.json)
的常数项差为 \(1.14\times10^{-13}\)。此处数值差只作核验，闭式由上面的矩递推给出。

按项目环境依次运行 `python src/v20puretri.py`、`python src/v20puretri_check.py`、`python tests/v20puretri_test.py`。
