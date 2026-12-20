# J10 能量分部后两支森林积分

本记录处理 [能量分部](../src/v20cycleeuler.py) 中
`G,H=partition(keys[1],c)` 的两种森林图。\(c=0,1,2\) 分别表示 FFF、FFA、FAA。
按 \(b=-\epsilon\) 存储 \(b^{-5}\) 至 \(b^1\) 的系数，均已应用
`normalise`，尚未除以本色的公共多项式
\[
 G_0=6+20b+16b^2,\qquad G_1=G_2=6+44b+96b^2+64b^3.
\]
表中每个质量结构的分部后分子项数依次为 46、107、135。
无 J 的循环图另行求解。组装时每一色将循环图与以下两张表相加后除以 \(G_c\) 一次。

## \(p=(3,4)\) 的双质量和

输入为 \(I=(13,15,15),(13,13,15)\)，均有 \(J=(10,)\)。
两表中每个分子的 \(b\) 次数、能量与角幂、带符号系数都相同。
两者的总质量分母次数都是 3，唯一差异是混合质量 Schwinger 参数多项式
\(u^{\#13-1}\)。所以在第一表的分子上乘 \(1+u\) 即给出两项之和。
代码在有限转移分数代换之前完成合并。

在 [FractionChart](../src/v20fraction.py) 中记
\((x,y,r,s,u,e,w)=(g_0,g_1,g_2,g_3,g_4,g_{10},g_{11})\)。
取 \(y=1\)，再令
\[
 (x_{\rm old},r_{\rm old},s_{\rm old},u_{\rm old})=(1+e)(x,r,s,u),
 \qquad \mathcal J=(1+e)^4.
\]
这使 \(x_{\rm old}+y+e\)、\(x_{\rm old}+y+r_{\rm old}+s_{\rm old}+e\)
以及后者加 \(u_{\rm old}y\) 的三个分母，除去公共因子 \(1+e\) 后分别成为
\(1+x,\ 1+x+r+s,\ 1+x+r+s+u\)。
按 \((w,r,x,e,u,s)\) 积分，第三至第五轴先对每个极点次数通分合并，
再执行分部递推。所得末轴连接维数为 152，字母为 \(0,\pm1\)。
每色分别检查了 32 个正实根穿越前缀，留数均精确抵消。
原坐标与新坐标各检查了 19 条射线，无未正则化方向。

[结果表](../results/v20edge10f.json) 的前三个幂中仅 FAA 的 \(b^{-3}\)
系数非零，取值 \(-2\)。[复核表](../results/v20edge10f_check.json)
针对 FAA 保留原坐标，改取 \(s=1\)，按 \((r,w,x,u,e,y)\) 求解。
末轴维数变为 120，七项系数逐一精确吻合。

## \(p=(0,4)\) 的单质量项

输入为 \(I=(13,15,15),\,J=(10,)\)。
交换支腿 \(2\leftrightarrow3\)，同时置换能量幂和角幂。
此时 \(p\to(1,4)\), \(J\to(6,)\)，质量掩码不变。
令 \(d=g_8\)，两次和与比的代换为
\[
 \bigl(r_{\rm refl},s_{\rm refl}\bigr)
 =\frac{r}{1+s}(1,s),\qquad
 \bigl(x_{\rm refl},d_{\rm refl}\bigr)
 =\frac{x}{1+d}(1,d),\quad
 \mathcal J=\frac{rx}{(1+s)^2(1+d)^2}.
\]
第一步由 [RatioFraction](../src/v20jthirteen.py) 执行。
第二步把 \(x_{\rm refl}+d_{\rm refl}\) 合为单变量 \(x\)，
使 \(u\) 轴的输入支持数依次为 1472、1526、1580，通分后都只余 150。
主计算取 \(r=1\)，依次积 \((w,s,d,u,x,y)\)，末轴维数为 198。
未反射的原坐标有 16 条射线，新坐标有 18 条，无未正则化方向。
每色末轴的 32 个穿越检查均精确为零。

[结果表](../results/v20edge10x.json) 中 \(b^{-5},b^{-4}\) 均为零，
\(b^{-3}\) 系数依次是
\[
 -\frac1{18},\qquad \frac1{18},\qquad \frac{1453}{96}-\frac{3\pi^2}{2}.
\]
[复核表](../results/v20edge10x_check.json) 的 FAA 项改取 \(y=1\)，
按 \((s,w,d,u,x,r)\) 积分，七项系数同样精确吻合。

## 复现与校验范围

两表统一通过 `['colors'][str(c)]['b'][str(i)]` 读取。
测试还对三色的坐标代换分别选取两个正有理点，以精确有理运算检查
\(b\) 指数对应的乘积及含 Jacobian 的有限级数。第一支额外比较两套裸质量核，
第二支直接比较未交换的 \(J=10\) 核与反射并施加两次变换后的 \(J=6\) 核。
额外的全程换序积分只做了 FAA。两条路径共用末轴周期表和角矩递推。

在项目目录设置原有 Python 环境后运行

```powershell
$env:PYTHONPATH="$PWD\build\lib;$PWD\src"
$env:OPENBLAS_NUM_THREADS="1"
$env:OMP_NUM_THREADS="1"
$env:PYTHONUTF8="1"
python src/v20edge10f.py
python src/v20edge10x.py
python tests/v20edge10f_test.py --transport
python tests/v20edge10x_test.py --transport
```
