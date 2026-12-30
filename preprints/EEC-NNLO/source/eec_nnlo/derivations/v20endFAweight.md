# 三阶零角接触项的权六检验

这个比较在 QCD 计算之外进行。只比较 \(C_F=C_A\) 后的权六部分，取不含 \(n_f\) 的三个颜色。给 \(\pi\) 赋权 1、\(\zeta_n\) 赋权 \(n\)，乘积的权相加。[Dixon、Moult 与 Zhu](https://arxiv.org/pdf/1905.01310#page=10) 在较低阶注意到，\(\delta(z)\)、\(\delta(1-z)\) 及删去两端奇异分布后的普通积分各自满足对应的最高权关系。这一观察可以用于检验三阶结果。本节没有将其作为积分输入。

[Koloğlu 等](https://arxiv.org/pdf/1905.01311#page=78) 式 (7.94)、(7.96) 给出 \(\mathcal N=4\) 超杨米尔斯理论两端接触系数。[其式 (7.17)–(7.19)](https://arxiv.org/pdf/1905.01311#page=64) 用总积分 \(1/2\) 和耦合 \(a_{\rm SYM}=g_{\rm YM}^2N_c/(4\pi^2)\)。本项目的树级总积分为 1，展开变量为 \(a=\alpha_s/(2\pi)\)，故在剥去 \(C_A^3\) 后，转换因子为 \(2\cdot 2^3=16\)。用 \(\mathcal T_6\) 表示权六投影，外部预测为
\[
 \mathcal T_6 V_0=3\zeta_3^2-\frac{109\pi^6}{1890},\qquad
 \mathcal T_6 V_1=-7\zeta_3^2-\frac{197\pi^6}{2520}.
\]
[Korchemsky](https://arxiv.org/pdf/1905.01444#page=24) 式 (4.14) 给出的两个普通矩经同样转换为
\[
 \mathcal T_6\mu_0=4\zeta_3^2+\frac{1027\pi^6}{7560},\qquad
 \mathcal T_6\mu_1=7\zeta_3^2+\frac{197\pi^6}{2520}.
\]
两个矩与接触项由守恒式关联，不能把四个等式当作四个独立物理约束。

[检查程序](../tests/v20endFAweight.py) 直接读取逐色结果。标志 `--partial` 只读 \(C_F^3\) 和 \(C_F^2C_A\) 两色的 \(V_0\)，它们的权六部分之和为 \(8\zeta_3^2-\pi^6/90\)。若三阶继续满足最高权关系，则 \(C_F C_A^2\) 的 \(V_0\) 必为
\[
 \mathcal T_6 V_{0,FAA}=-5\zeta_3^2-\frac{44\pi^6}{945}.
\]
程序不带参数时，从全树和三体虚修正的最终匹配结果取第三色，再分别计算四个差值。

## 验算结果

[逐色记录](../results/v20endFAweight.json) 给出如下两端系数。

|色项|\(\mathcal T_6 V_0\)|\(\mathcal T_6 V_1\)|
|---|---:|---:|
|\(C_F^3\)|\(-4\zeta_3^2-197\pi^6/945\)|\(-8\zeta_3^2-4\pi^6/45\)|
|\(C_F^2C_A\)|\(12\zeta_3^2+373\pi^6/1890\)|\(8\zeta_3^2+11\pi^6/3780\)|
|\(C_F C_A^2\)|\(-5\zeta_3^2-44\pi^6/945\)|\(-7\zeta_3^2+59\pi^6/7560\)|

独立求出的第三色与上面的预期一致。逐列求和并对照外部结果，依次得到
\[
 \mathcal T_6\left(\Delta V_0,\Delta V_1,\Delta\mu_0,\Delta\mu_1\right)=(0,0,0,0).
\]
其中 \(\Delta\) 表示扣去换算后超杨米尔斯理论的同一分量。此结论只涉及三阶和上述两种权六常数，不推断有限角度普通函数或更高阶项相等。

复算时运行

~~~powershell
$env:PYTHONPATH="$PWD\build\lib;$PWD\src"
python tests/v20endFAweight.py
~~~
