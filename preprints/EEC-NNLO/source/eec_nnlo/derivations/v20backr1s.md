# 平衡四体面的软圈留数

设 \(h=1+b,\ b=-\epsilon\)。以 [平衡面的变量](../src/v20backm1rv_core.py) 定义裸 RV 的辅助积分
\[
 H(\chi,b)=\frac{e^{-3\gamma_E b}\cos\pi b}{2h\Gamma(h)^2}
 \int_0^1dX\,dY\,dt\ (1-X)^2(1-Y)^2
 [XYt(1-t)(1-X)^2(1-Y)^2]^{\chi b}\,{\cal M}_{\rm RV}(S,b).
\]
这里仅取 \(t=0,1\) 软圈对 \((\chi+2)^{-1}\) 的贡献。该量是求 \(m=1\) 物理支的中间数据，仍需同其它极面组装。

## 结果

定义
\[
 G=e^{-3\gamma_Eb}\cos\pi b\,
 \frac{\Gamma(1-b)^4\Gamma(1-3b)^2}{\Gamma(1+b)\Gamma(1-4b)^2},
 \qquad D=b^4(1+b)^2(1-2b)^2(1-4b)^2.
\]
两端点留数之和的前三色依次为
\[
 \begin{aligned}
 F^3&\quad-\frac{G}{D}\, b^2(1-b)^4(1-3b)^2,\\
 F^2A&\quad\frac{G}{D}(1-b)^3(1-3b)
       (3b^4+2b^3-17b^2+12b-2),\\
 FA^2&\quad-\frac{G(1-b)^2}{4(1+b)D}
 (9b^7+21b^6-86b^5+418b^4-695b^3+453b^2-124b+12).
 \end{aligned}
\]
其余颜色为零。[精确表](../results/v20backr1s.json)包含两端各自的有理系数及合并后至 \(b^0\) 的展开，terms 为颜色序号、b 次数、精确系数。整体已包含留数的 \(1/b\) 与上式归一化。单端点的 \(b^{-5}\) 项在两端相消，合并的 \(b^{-4}\) 系数为 \((0,-2,-3)\)，\(b^{-3}\) 系数为 \((0,4,10)\)。

## 软圈与平衡测度

先取 \(\tau=1-t\)。另一端令 \(\tau=t\)，并置换两条旁观腿。令
\(a=X/(1-X),\ p=Y/(1-Y),\ B=1+a,\ C=1+p\)。
将边乘 \(BC\)，则
\[
 \hat s_{01}=1,\quad \hat s_{02}=p\tau,\quad \hat s_{03}=p(1-\tau),
 \quad \hat s_{12}=a(1-\tau),\quad \hat s_{13}=a\tau,\quad \hat s_{23}=ap.
\]
用十进制掩码记子集质量，
\[
 \hat s_7=B+(p-a)\tau,\quad \hat s_{11}=C+(a-p)\tau,\quad
 \hat s_{13\ {\rm mask}}=pB,\quad \hat s_{14\ {\rm mask}}=aC,\quad \hat s_{15}=BC .
\]
[圈分子](../src/v20kernel.py)每项在原边上的齐次度是 \(-1+b\)。改到帽变量时要多乘 \((BC)^{1-b}\)。因此在 \(\chi=-2\) 时，纵向测度变成
\[
 (ap)^{1-2b}(BC)^{-3+5b}\,d\log a\,d\log p.
\]

以 N 表示圈参数个数，以 \(d\) 表示 Laplacian 次数，记 \(A=N-2-d\)。圈积分为
\(\Gamma(A-b)\int_{\Delta_{N-1}}\prod_i\beta_i^{\nu_i} F^{-A+b}\)，
\(F=\sum_{i<j}\beta_i\beta_j\hat s_{M_i\triangle M_j}\)。
所需缩放恰令 \(F\) 为 \(\tau^2\) 阶，故与测度的 \(\tau^{\chi b}\) 一起给 \(\tau^{(\chi+2)b}\)。
[独立支持枚举](../tests/v20backr1s_fan.py)对每个端点和圈链列出
\[
 u_i\ge0,\qquad u_i+u_j+\operatorname{ord}_\tau(\hat s_{M_i\triangle M_j})\ge f .
\]
只对非零弦施加约束。以 \(N+1\) 个独立约束取等号，解 \(u_i,f\) 并保留 \(f=2\)。[核验](../results/v20backr1s_fan.json)确认全部 1016 族只有 193 个区域，均为一个中心 \(u_c=0\)，其余 \(u_i=1\)。其中 \(t=0\) 有 69 个，\(t=1\) 有 124 个。它们恰好对应 [原有的 193 轴](v20backm4.md)，两个计算的边赋值相同，整数下界和所需源的集合相同，故可直接读其筛选缓存。

选择 \(\beta_c=1\) 的投影坐标，令其余 \(\beta_i=\tau z_i\)。按 \(M_i\triangle M_c\) 标记 z，左组为 \(\{1,4,5\}\) 的子集，右组为 \(\{2,8,10\}\) 的子集，5、10 两个标记都在。定义
\[
 X_1=1,\ X_4=a,\ X_5=B,\qquad Y_2=1,\ Y_8=p,\ Y_{10}=C.
\]
于是
\[
 F/\tau^2=F_0+\tau F_1,\quad
 F_0=p z_5+a z_{10}+\left(\sum_L X_i z_i\right)\left(\sum_R Y_i z_i\right),
 \qquad F_1=\sum_{i\in L,j\in R}z_iz_j\,\partial_\tau\hat s_{i+j}.
\]
若分子的边幂为 \(S_{ij}\)，外分母掩码重数为 \(E_i\)，本项 τ 的 dlog 整数阶为
\[
 k=N+\sum_{i\ne c}\nu_i-2A+S_{02}+S_{13}-E_5-E_{10}.
\]
只取 \(k\le0\) 且取 Taylor 次数 \(-k\)。这一步用到
\[
 (1-\tau)^{S_{03}+S_{12}-E_6-E_9-2b}
 (1+\tau(p-a)/B)^{-E_7}(1+\tau(a-p)/C)^{-E_{11}}
 (1+\tau\sum z_i)^{2A-2b-N-\sum\nu_i}.
\]
另外对 \(F\) 取 j 阶给 \((-F_1)^j/j!\) 与 \(\Gamma(A')F_0^{-A'}\)，其中 \(A'=A-b+j\)。

## 把全部积分化为 Gamma 函数

令 z 的 dlog 幂为 \(m_i\)，左右组的幂和为 \(P,Q\)，\(u=P-A',v=Q-A'\)。把两组变量分别换到各自的总量和单纯形分数。对两个总量取倒数，可直接用 Dirichlet 积分，得到
\[
 \frac{p^v a^u}{B^vC^u}\prod_L X_i^{-m_i}\prod_R Y_i^{-m_i}
 \frac{\Gamma(-u)\Gamma(-v)\Gamma(m_5+v)\Gamma(m_{10}+u)
       \prod_{i\ne5,10}\Gamma(m_i)}
      {\Gamma(P+Q-A')}.
\]
余下每个单项恰为 \(a^{1+i-b}p^{1+j-b}B^{-3+l+4b}C^{-3+n+4b}\)，故再乘
\[
 \mathrm{B}(1+i-b,2-i-l-3b)
 \,\mathrm{B}(1+j-b,2-j-n-3b).
\]
所有参数都可先用独立幂移到收敛域，再作亚纯延拓。这些 Gamma 的斜率均非零，因而在一般 b 下对 \(\chi=-2\) 正则。最后的 \(\int_0^1\tau^{(\chi+2)b}\,d\log\tau\) 给 \(1/[b(\chi+2)]\)。移到 \(\Gamma(1+s b)\) 后即得上述公共 G 和有理系数。

[主程序](../src/v20backr1s.py)按 193 轴收缩 436690 条合并后的源。另一个[固定单纯形程序](../tests/v20backr1s_check.py)保留原 \(X,Y\)，不把边除以 \((1-X)(1-Y)\)，并直接令 \(\alpha_c=1-\tau\sum z_i\)。于是 \(F_1\) 另含 \(-[(1-X)Yz_5+X(1-Y)z_{10}]\sum z_i\)，投影幂改为 \((1-\tau\sum z_i)^{\nu_c}\)。每轴每个存在的整数阶抽一条，覆盖 \(-3,-2,-1,0\)，[476 条逐项核对](../results/v20backr1s_check.json)全部满足有理函数恒等式。

