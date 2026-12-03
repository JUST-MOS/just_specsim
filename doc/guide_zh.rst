生成 JUST 模拟光谱
==================

:doc:`English <guide>`

安装软件并准备模板
------------------

在独立的 Python 3.10 或更高版本环境中进入仓库根目录。包元数据未声明运行依赖，因此需要显式安装科学计算库。

.. code-block:: sh

    python -m pip install numpy scipy astropy fitsio healpy speclite matplotlib
    python -m pip install -e .

从 `DESI DR1 basis-template archive <https://data.desi.lbl.gov/public/dr1/spectro/templates/basis_templates/v3.2/>`__ 下载 ``bgs_templates_v2.3.fits`` 到 ``example/DESI_templates/``。v3.2 是模板集合版本，BGS 文件有独立的版本号。目录中若有多个 BGS 文件，程序选取修改时间最新的一个。比较不同运行结果时，请记录实际文件名和校验和。

生成源光谱
----------

按以下方式启动 Python。读取模板和仓库自带的发射线数据时，程序均使用相对于当前工作目录的路径。

.. code-block:: sh

    cd example
    python

.. code-block:: python

    from just_specsim import SpectrumMaker

    maker = SpectrumMaker()
    wave, flux, meta, objmeta = maker(z=0.1, Mr=-21, color=0.5, seed=1)
    print(wave.shape, flux.shape, meta["TEMPLATEID"], meta["MAG"])

程序在模板目录中按静止系 r 波段绝对星等和 g−r 颜色寻找最近邻（波段移至 z = 0.1）。随后将模板移到指定红移，并按该模板在目录中的 DECam r 视星等归一化。返回数组的单位和形状见 :doc:`API 说明 <api_zh>`.

模拟一次观测
------------

在同一环境中安装配套的 ETC。退出 Python，在 example 目录执行以下命令。

.. code-block:: sh

    cd ..
    python -m pip install "git+https://github.com/JUST-MOS/just_etc.git"
    python example/simulate_justspecsim_spectrum.py \
      --just-specsim-root . --redshift 0.1 --absolute-magnitude-r -21 \
      --color-gr 0.5 --apparent-magnitude 19.5 --exposure-time 900 \
      --exposures 2 --template-seed 1 --noise-seed 42 --output output/mock.fits

此例将星系缩放到 r = 19.5 AB，并模拟两次各 900 s 的曝光。绝对星等参与选择光谱形状，视星等设定观测流量。脚本对所有波长乘以同一缩放因子，并在调用 ETC 前转换为物理流量密度。seeing 参数是 800 nm 处的 FWHM（角秒），天顶角单位为度，有效半径单位为角秒。

输出为 ``output/mock.fits`` 和 ``output/mock_spectrum.png``。FITS 文件包含 FIBERMAP，以及 B、R、Z 三个波段各自的波长、流量、逆方差和分辨率数组。主头中的 ``SIMTID``、``SIMMAG``、``OBSMAG``、``SIMSEED``、``RNGSEED``、``EXPTIME`` 和 ``NEXP`` 分别记录模板、缩放前后星等、两类随机种子及曝光配置。使用 FastSpecFit 样本拟合红移和统计恢复率的步骤见 `研究流程 <https://github.com/JUST-MOS/just_specsim/blob/main/research/lenghu_bgs/README_zh.md>`__.
