# 磁通球面上的精确谱求和规则与传播函数的刚性

[English](README.md) · [参考表与数据字段](reference/README.md) · [软件引用信息](CITATION.cff)

本仓库提供[刘东旭（Dongxu Liu）](https://orcid.org/0009-0009-5898-5029)的预印本 [*Exact spectral sum rules and propagator rigidity on a magnetized sphere*](https://zenodo.org/records/25375606) 所用的复算程序与参考数据。程序从数学公式和固定随机种子生成输入，运行时无需原研究项目、外部数据或 AI 服务。

## 先用标准库核对精确结果

在 `verify.py` 所在目录运行以下命令。

```sh
python -B -S verify.py --exact-only --compare
```

程序用递推式、阶乘公式和幂矩积分逐项对照 594 组有理数结果，并检验四节点反例、八种磁通同时相容的构造和单极点缺陷。后者应严格等于 5/336。

## 完整复算

建议使用 64 位 Python 3.13。参考环境为 Windows x64、Python 3.13.0、NumPy 2.2.6 和 SciPy 1.14.1。首次安装依赖需要访问软件源或准备本地安装包，之后可以离线计算。

**Windows PowerShell**

```powershell
py -3.13 -m venv .venv
.\.venv\Scripts\python.exe -m pip install -r requirements.txt
.\.venv\Scripts\python.exe -B verify.py --compare --output results
.\.venv\Scripts\python.exe -B show_tables.py results/numerical.json
```

**Linux 和 macOS**

```sh
python3.13 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
.venv/bin/python -B verify.py --compare --output results
.venv/bin/python -B show_tables.py results/numerical.json
```

- `--compare` 在完成计算后才读取[精确结果](reference/exact.json)和[数值结果](reference/numerical.json)。去掉该选项即可完全独立计算。
- `--output results` 将新结果写入尚不存在的目录。再次保存请换一个目录名。只想重复检验时可以省略该选项。
- 若只想查看随附的参考值，可以直接运行 `python -B show_tables.py reference/numerical.json`，输出补充材料中的表 S1 和 S2。
- 任一检验失败都会返回非零退出码。末位浮点误差可能随系统和线性代数库变化，比较时使用程序设定的容差。

## 怎样判断结果

| 检验 | 参考值 |
|---|---|
| 20 组源及其共轭 | 最大矩阵残差 9.05 × 10⁻¹⁵ |
| 30 个带符号读数 | 最大绝对误差 2.39 × 10⁻¹⁵ |
| 372 组 Gauss–Jacobi 积分 | 最大系数误差 2.64 × 10⁻¹⁴ |
| 不同源对照 | 轻态矩阵变化 3.18 × 10⁻¹⁵，求和残差 54.13 |

最后一项刻意给两类耦合使用不同的源，预期会出现较大的求和残差。程序以此检验共同源假设。表中数值均由程序计算得出，论文中的全称结论依靠解析证明。

[校验清单](SHA256SUMS.txt)记录原始三份计算脚本、依赖清单和两份参考 JSON 的 SHA-256。OpenAI Codex 协助编程和整理文档。

## 引用与许可

引用数学结论时，请注明预印本出处。

> Liu, D. (2026). *Exact spectral sum rules and propagator rigidity on a magnetized sphere* (Version 1.0) [Preprint]. Zenodo. [https://doi.org/10.5281/zenodo.25375606](https://doi.org/10.5281/zenodo.25375606)

引用计算结果时，请按[软件引用信息](CITATION.cff)注明所用的软件版本或 Git 提交号。随预印本 1.0 版归档的代码与软件 1.0.0 版的提交 [`3116e2f`](https://github.com/nnrj/spectral-sum-rules/commit/3116e2fa9be99ea16eb68e40fc8e783092b2457e) 一致。

软件及说明文档采用 [MIT 许可](LICENSE)，两份参考 JSON 采用 [CC BY-NC 4.0 许可](reference/LICENSE.md)。
