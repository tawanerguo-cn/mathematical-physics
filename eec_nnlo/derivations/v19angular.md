# v19 停算笔记 · 纯角交面

接 [指数减除](v19soft.md)。本页记录已有程序的约定，尚待完整审阅。对三条硬腿定义 \(L_P=s_{Pi}s_{Pj}/s_{ij}\)，小角 ab 用交比 \(s_{ab}s_{ij}/(s_{ai}s_{bj})\) 定标。两不交对各取交比到一，嵌套对取内角交比小于外角交比，外角到一。径向分别产生 \(1/b^2,1/(2b^2)\)。这一选择只定义延拓。改变边界后必须同步改其它项。

用 v10forest 的三个劈裂核并含颜色 F、N、f。令 \(P_i\) 为母腿 i 的各核乘 \([x(1-x)]^{2b}\) 积分之和，\(c_i=2C_i\)，\(G=e^{2\gamma_E b}\Gamma(2b)\)，\(J=e^{4\gamma_E b}\Gamma(4b)\)，\(d_i=P_i-c_iG\)。两不交对给 \(d_i d_j s_{ij}^{2b}\)。嵌套结果乘 \(L_i^{2b}\)，其系数为
\[
 \frac12\left\{ c_i[(c_i-N)G^2+J(NG-d_g)]
 +\sum_{i\to jk}\int p_{i\to jk}(x)[x(1-x)]^{2b}
 [x^{2b}(d_j-(c_i+c_j-c_k)G/2)+(j\leftrightarrow k,x\leftrightarrow1-x)]dx\right\}.
\]
括号中 d 是内劈裂减内软，第二项来自外软对两个女儿的色权。D 的两个角次序给 \(c_i^2G^2+c_iJP_g\)，O 给 \(c_i[(2c_i-N)G^2+3NJG]\)。共同乘 \(k^2/b^2\) 和全维硬树。详见 src/v19extend.py 与 v19jets.py。results/v19jets.json 存去硬尺度幂的精确系数。v19flag.py 用两组固定能量四方位平均直接核验五腿。初版对固定母腿额外除三，造成整体系数差三，已修正。最深点最大相对差约 0.000196。

在 b=0 得两夸克一胶子的角双极系数，依次按 FFF、FFA、FAA、FFf、FAf 为
\((4\zeta_2+2,31/4-\zeta_2,3(1+\zeta_2)/2,-4,-1/2)\)。
四体零阶插入按外腿 Casimir 和给双胶态 \(2F+2N\)，四夸克态 \(4F\)。用旧 NLO 正规差时须减去新旧延拓的差。src/v19angular.py 中 endpoint 的 diff 即此差，包含指数单软与共线径向，已剥硬树。把 D、共线、角双极相加再扣 diff，与 v15forest.RR_double 在独立三边对数下的四极到双极一致。再补 [v17check 第三节](v17check.md) 中由 NLO 得到的正规差。此比较共享 NLO 物理输入，不是对有限谱的独立验证。
