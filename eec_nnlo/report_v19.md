# v19 本地迁移检查点 · 按用户要求停算

这是 v18 完整项目加停算时已有的 v19 工作。保留 report_v18.md。完整物理 C(z)、端点和第一矩去切均未完成。Born 归一，CDR，a=αs/(2π)，b=−ε。

## 本地启动

建议 Linux x86_64 或 WSL2，Python 3.12。解压后进入 eec_nnlo 运行。不要在已有改动的目录中直接覆盖。

~~~bash
sha256sum --quiet -c SHA256SUMS
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
export PYTHONPATH="$PWD/build/lib:$PWD/src" OPENBLAS_NUM_THREADS=1
bash tests/quick_v19.sh
python src/v19eval.py 0.5 C
~~~

完整回归为 bash tests/resume.sh。停算前 v18 完整回归和 v19 快测分别通过。打包时只核文件哈希，未重跑新包完整回归。build 中环境、编译产物和可重建的大中间表省略。例程只计算 D、col(S−O) 和两类角交面，只有四极和三极可直接读作完整裸 RR。不要把常数列当作物理 C。

## 研究交接

- [五体指数减除](derivations/v19soft.md) 有正文。混合尺度真分子消极，软项积分、72 种四腿标号率及交叠枚举分别见 src/v19mix.py、v19insert.py、v19col.py、v19cover.py。
- [角投影笔记](derivations/v19angular.md) 是停算时的推导摘要，需继续审阅。双极还要加四体正规差。18 项符号比较通过，详见 results/v19angular.json。
- [RV 分离图](derivations/v19rv.md) 已积 912/10002 个行与对。另有 [Schwinger 三极商空间](derivations/v19q.md) 的减除审计。各路线有重叠，不能重复加。重建大表用 python src/v19qface.py。
- [第一矩](derivations/v19a.md) 新提议的固定十边切结果与旧提议偏移明显。没有把外部值用于拟合。需控制重尾与其它列的调节差异。
- 下一处关键缺口是 S−O 扣共线投影后的四体余差在 b 的一次、二次项，以及 R* 扣双角面后的单角面和有限余项。再与 RV、VV、UV 逐色重组。单态另验。
