JUST 光谱模拟
=============

`English <README.rst>`__

本项目用于模拟交通大学光谱望远镜（JUST）的星系光谱，并研究不同曝光时间下 Redrock 成功恢复参考红移的比例。

选择工作流程
------------

* `生成单天体模拟观测 <doc/guide_zh.rst>`__。用静止系绝对星等和颜色选择 DESI 亮星系巡天（BGS）模板，再用 JUST ETC 加入仪器响应和噪声，输出 Redrock 可读取的 FITS 文件。
* `生成目标目录并回填拟合结果 <doc/api_zh.rst>`__。固定模板文件和校验值，指定 DECam r 总视星等，按目标编号派生随机种子。母表保留模拟失败或缺少拟合记录的目标。
* `复现冷湖 BGS 实验 <research/lenghu_bgs/README_zh.md>`__。在两种天空背景模型下模拟 DESI EDR 星系的 FastSpecFit 模型光谱，再拟合红移。运行完整的小样本复现实验需要 Gravity 上的课题组归档数据。
* `查看已有结果 <research/lenghu_bgs/results/README_zh.md>`__。公开数据表包含两种光纤模型的逐目标拟合结果、成功率曲线和曝光时间阈值。

安装软件包
----------

在独立的 Python 3.10 或更高版本环境中克隆仓库并安装软件包。

.. code-block:: sh

    git clone https://github.com/JUST-MOS/just_specsim.git
    cd just_specsim
    python -m pip install -e .

参阅 `0.2.0 更新记录 <doc/changes_zh.rst>`__，了解 BGS 目标目录、默认天顶角变化和 JUST ETC v1.2.1 兼容性。BGS 基础模板库需单独下载。

运行源码测试时，先执行 ``python -m pip install -e ".[test]"``，再执行 ``python -m pytest py/just_specsim/test research/lenghu_bgs/test_workflow.py``。安装 JUST ETC v1.2.1 后可用 ``python -m pytest example/test_etc_bridge.py`` 验证两个软件的兼容性。

快速上手：复核公开结果表
------------------------

在仓库根目录运行以下命令，即可从自带的数据表复算红移恢复统计量。

.. code-block:: sh

    python -m pip install numpy scipy pandas
    python research/lenghu_bgs/verify_results.py

验证成功时会报告已检查 52 条成功率曲线和 8 个阈值。生成光谱所需的软件安装步骤和模板下载方式见上方单天体指南。

许可
----

`BSD-3-Clause <LICENSE.rst>`__ 为本项目的许可证。随仓库保存的 Tractor DR9.4 参考代码采用独立的 `GPLv2 <research/lenghu_bgs/frozen_code/high_sersic_legacy_20261121/reference/tractor_dr9_4/LICENSE>`__.
