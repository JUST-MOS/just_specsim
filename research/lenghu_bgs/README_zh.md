# 冷湖 JUST BGS 红移恢复实验

[English](README.md) · [结果与版本索引](results/README_zh.md)

本流程用 DESI EDR 深场星系的 FastSpecFit 模型生成 JUST 模拟观测，比较不同曝光时间和天空背景下 Redrock 恢复参考红移的比例。仪器响应、噪声和光纤耦合由 `just_etc` 提供。

## 样本和模拟条件

测试集含 1,332 个星系，满足 0.1 < z < 0.4、消光修正后的 BASS r 总星等 < 20.5，其中 578 个满足 r < 19.5。参考红移与输入光谱模型共享部分信息，选定深场样本的结果外推到其他星系总体时需考虑选择效应。

亮夜和暗夜均采用外推至冷湖 4200 m 的天空背景模型。源光的大气透过率采用原始 Qiu+ESO 分段模型。后续平滑衔接的大气模型单独存档。结果反映给定工程参数下的模拟性能。标准暗夜的直接拟合使用旧光纤模型，后续给出的 600 s 标称曝光映射属于探索性估计。

## 复核公开结果

安装 NumPy、SciPy 和 pandas 后，在仓库根目录运行 `python research/lenghu_bgs/verify_results.py`。该脚本核对交付文件哈希，并从逐目标拟合结果复算成功率曲线和阈值。重新模拟与拟合所需的数据见下文。

## 环境与数据

使用 Python 3.12、`just_etc`、NumPy、SciPy、Astropy、pandas、Numba、speclite、fitsio、DESI 的 desispec 和 desitarget，以及 Redrock 0.15.4 和对应的拟合模板。固定与 Redrock 0.15.4 兼容的 NumPy 1.x 环境，该版 Redrock 调用了 NumPy 2 已移除的数组方法。Gravity 运行记录保存了实测软件版本。

Gravity 课题组目录为 `/home/Survey/JUST/share/bgs_etc_redrock_20261123/`。其中 `historical_study/` 含冻结的 FastSpecFit 输入、完整结果和运行记录，`redrock_templates_0p15p4/` 含十个拟合模板。使用归档清单核对 SHA-256。`specsim_basis_templates/` 专供另一项 SpectrumMaker 示例使用。

## 复现五个星系的对照实验

从仓库根目录执行，将四个路径改为实际位置。`BGS_ETC_PACKAGE` 指向含 Python 模块的包目录，输出写入归档以外的新目录。以下示例在两种天空背景下分别模拟 750 s 曝光。

```sh
BGS_STUDY=/path/to/historical_study
BGS_ETC_PACKAGE=/path/to/just_etc/py/just_etc
BGS_TEMPLATES=/path/to/redrock_templates_0p15p4
BGS_OUTPUT=/path/to/new_run

python research/lenghu_bgs/workflow.py simulate \
  --data-root "$BGS_STUDY" --etc-package "$BGS_ETC_PACKAGE" \
  --count 5 --times 750 --output "$BGS_OUTPUT/spectra.fits"

python research/lenghu_bgs/workflow.py fit \
  --data-root "$BGS_STUDY" --etc-package "$BGS_ETC_PACKAGE" \
  --spectra "$BGS_OUTPUT/spectra.fits" --template-dir "$BGS_TEMPLATES" \
  --processes 2 --output-prefix "$BGS_OUTPUT/redrock"

python research/lenghu_bgs/workflow.py summary \
  --data-root "$BGS_STUDY" --results "$BGS_OUTPUT/redrock.csv" \
  --scan-count 1 --output "$BGS_OUTPUT/summary.csv"
```

`simulate` 写入模拟光谱，`fit` 运行 Redrock 并生成逐目标 CSV，`summary` 按星等上限、天空背景和曝光时间统计。分母含所有尝试的目标；成功要求 ZWARN = 0、DELTACHI2 > 40 且 |z_fit − z_VI| / (1 + z_VI) < 0.0033。单侧 Clopper–Pearson 下限按 `--scan-count` 指定的时间点数作 Bonferroni 校正。此例只有一个时间点。五目标实验用于核对流程，完整样本统计见结果索引。

短曝光（125、250、500 s）和长曝光（750 至 3600 s）应分开调用。入口脚本在临时目录重建原始布局，输出路径必须在归档之外。用 `compare_spectra.py` 和 `compare_redshifts.py` 按目标、天空和曝光时间匹配历史结果。冻结脚本及哈希保存在 `frozen_code/` 和 `frozen_code_manifest.json`。其中 Tractor DR9.4 参考实现保留独立的 GPLv2 许可证。

## 数据与软件来源

- [DESI EDR FastSpecFit](https://data.desi.lbl.gov/doc/releases/edr/vac/fastspecfit/)
- [Redrock](https://github.com/desihub/redrock) 和 [Tractor DR9.4](https://github.com/dstndstn/tractor/tree/dr9.4)
- 英文指南记录的 Astropy/FITS 验证流程参考 [Scientific Agent Skills](https://doi.org/10.48550/arXiv.2609.00065)。
