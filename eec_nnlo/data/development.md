# 试算记录与失效模式

- 初稿 \(B_f(0.5)\) 为 −15.22707966，修正一个因子后为 −14.83633791，闭合后为 −15.081314635803475。早期 SS 的方位方差大四倍，且换 r 少乘 \(1-t\)。复现失效可在 src/bubbles.cpp 中分别把方差扩大四倍或去掉 SS 测度 A。当前代码已通过迹和各向同性检验。
- 直接三重积分在半角 PS 约 66.48600930，闭式为 66.4860091526588664。原始求积有分辨率误差，见 results/bubbles_direct.csv。以二维积分、独立角核和 NLO 整体结果区分输入错误与数值误差。
- 首次纯函数图 JSON 编码遇到 FLINT 整数无法标准序列化，已在 encode 时显式转成 Python int。复算用 python src/ps_generate.py。
- 极端输入用字符串传入。曾发现 50 位 9 的点，24 位目标在转换输入后仅约 16 位。已在读取十进制前给额外位数。测试见 data/nf2_action.log。0.0 表示两次之差低于比较精度。
- 五体标量积分的首版 Gauss–Jacobi 权重没有正确纳入 m 因子，第二版发现超几何连接公式正则项符号反了。两版首次偏差存 rr_master_grid_fail.log 和 rr_master_sign_fail.log。现改用 sqrt(m) 作变量，保留 \(+\epsilon/(1+\epsilon)\)，另用正负步长确认到有限项。
- 单态 qqg 首次未对称化的试验、端点接触项高精度读取错误另见 amplitude_qqg_unsym_failed.log 与 endpoints_contact_longrow_failure.log。硬函数矩中的 beta 因子曾少一阶，使三圈有限部有有理数偏差，现补至必要阶并用 SIA 附件交叉验证。EERAD3 原始输出、截断扫描及试跑读数见 reference_eerad。
- 从单独解压目录运行快速回归时，原启动脚本覆盖外部 PYTHONPATH，令程序找不到 python-flint。已在 tests/quick.sh 与 tests/suite.sh 中保留其原值。干净副本重新通过清单校验、快速测试、三体 G20 对照、五体核重建、数值示例和合表。见 clean_copy.log。
