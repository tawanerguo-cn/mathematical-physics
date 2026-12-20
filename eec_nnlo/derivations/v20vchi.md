# 平衡四体硬圈在 \(\chi=0\) 的主部至 \(b^0\)

[系数表](../results/v20vchi_hardXY.json) 沿用[原硬圈约定](v20backm1rv.md)，取 \(b=-\epsilon\)。每项为颜色编号、\(b\) 次幂、\(\chi\) 次幂和符号系数，未列者为零。字段 terms 是 \(X+Y-XY-Xt-Yt+XYt\)，plus_t 另含[两个 t 单面](../results/v20backr1t_full.json)，不能再加一次。均已乘物理相位。此表覆盖 \(\chi=0\) 主部，不含其余极点和无穷远正则项。

## 原迹与权五常数

盲目沿用旧迹会漏掉 \(b^5\) 与五重极点相乘的可能贡献。原始单项含 \(D^d\) 与 \(E_0\) 次圈平方。每次由拉普拉斯项引入一个 D，至少消耗一次圈平方，故只需重取 \(d+E_0\ge 5\)。[补迹程序](../src/v20vchi_trace.py) 保留此集合，在 \(D=4+2b\) 展开后严格选 \(j=5\)。利用原归约的线性，先把这一列临时编号为 4，归约后整体乘回 b。再与旧 14 个分块合并。[原始记录](../results/v20vchi_trace.json.gz) 保存 21 组补项与 40 组合并项，含旧分块哈希。超过五阶的迹不影响此次所求系数。

外层正规积分最高出现五个字母的 GPL。将 \(u\) 变为 \(1-u\) 后字母取 \(0,1,2\)。[常数归约](../src/v20vchi_weight.py) 沿用 shuffle、stuffle、分配和路径反演恒等式，在权五的 243 个词上附加八个坐标
\[
 \zeta_5,\quad\zeta_2\zeta_3,\quad L^5,\quad L^3\zeta_2,\quad
 L^2\zeta_3,\quad L\zeta_2^2,\quad
 {\rm Li}_5(1/2),\quad L\,{\rm Li}_4(1/2),\qquad L=\log 2 .
\]
有理消元达到秩 243。无需假定八个实常数线性无关。另将路径在 \(1/2\) 切开，分别用正向和反向的幂对数级数核对[全表](../results/v20vchi_weight.json)。在 \(x^n\log^k(x)/k!\) 基中，长度 \(\ell\) 的系数绝对值不超过 \((\ell+1)!\)。逐字积分时，非零字母在第 n 阶至多累加 n 个前项，三角回代除以 n，最多累加 \(\ell+1\) 项。零字母不增大此界。截到 \(n=N\) 的单词余量取 \(2(\ell+1)!\,2^{-N}\)。256 位球运算、\(N=196\) 时 243 个差球全含零，最大绝对上界约 \(3.34\times10^{-56}\)。

## 主部重建与核查

[十二个样本](../results/v20vchi_samples.json.gz) 取 \(\chi=1,\dots,12\)。单面尚需除以 \(b\chi\)，故算至 \(b^1\)，交面除以 \((b\chi)^2\)，故算至 \(b^2\)。先分别乘
\[
 \chi^2(\chi+1)^2(2\chi+1)(3\chi+1),\qquad
 \chi(\chi+1)(2\chi+1).
\]
按[原推导](v20backm1rv.md)的保守上界，所得 \(b^p\) 系数的多项式次数分别不超过 \(p+9,p+7\)。用前向差分重建并逐项核对高阶差分为零。最高阶单面实际次数 9，交面 7。展开回 \(\chi=0\) 后乘共同 Gamma 因子并去重。旧负幂与各分项逐项相同。由硬 t 面独立算出的三重、二重系数分别与 xy、xt 交面一致，七色六个 b 阶共 84 项，含零。合并 t 面后，全部半参数多对数与 \(\log 2\) 消去。

[读取接口](../src/v20vchi.py) 的 \(\texttt{evaluate(0,-1,True)}\) 返回含 t 的 \([b^0\chi^{-1}]\) 七色精确向量。复算时在项目目录将 build/lib、src 加入 PYTHONPATH，按下列次序执行。已有正式结果时仅需末行做短验证。首行需要原 14 个硬面分块。

~~~powershell
python -B src/v20vchi_trace.py
python -B src/v20vchi_weight.py
python -B src/v20vchi_sample.py 1 12
python -B src/v20vchi.py
python -B tests/v20vchi_check.py
~~~
