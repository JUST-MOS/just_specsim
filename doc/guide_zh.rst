生成 JUST 模拟光谱
==================

:doc:`English <guide>`

安装软件并指定模板
--------------------

以下示例均从仓库根目录运行。请在独立的 Python 3.10 或更高版本环境中安装软件。安装时会自动引入 BGS 源谱生成所需的运行依赖。

.. code-block:: sh

    python -m pip install -e .

从 `DESI DR1 基础模板库 <https://data.desi.lbl.gov/public/dr1/spectro/templates/basis_templates/v3.2/>`__
下载 ``bgs_templates_v2.3.fits`` 到 ``example/DESI_templates/``。
模板集合的版本为 ``v3.2``。本例所用 BGS 文件名中的版本为 ``v2.3``，
FITS 主头记录的 ``VERSION`` 为 ``v2.2``。程序会提示两者不同。
下方 SHA-256 对应该示例文件。若指定的版本或校验值不匹配，程序会停止，请先核对所用文件。

生成源光谱并核对视星等
--------------------------

.. code-block:: python

    from pathlib import Path
    from just_specsim import SpectrumMaker
    from speclite.filters import load_filter

    basis = Path("example/DESI_templates/bgs_templates_v2.3.fits").resolve()
    options = dict(template_file=basis, template_version="v2.3",
                   header_version="v2.2",
                   template_sha256="7b9382e518abbb71bb18b8d9362067031141bd86d6103ab813bb44fdd94652b1")
    maker = SpectrumMaker(**options)
    wave, flux, meta, objmeta = maker(
        z=0.1, Mr=-21., color=0.5, target_ids=[10001], seed=1,
        apparent_magnitude=19.5)
    print(maker.basis, meta["TEMPLATEID"], meta["SEED"])
    print(load_filter("decam2014-r").get_ab_magnitude(flux * 1e-17, wave))

程序按静止系 r 波段绝对星等和 g−r 颜色选择最近邻模板，参考滤光片移至 z = 0.1。
目标红移决定观测系波长。``apparent_magnitude`` 控制展宽、重采样后整条光谱的总 AB 视星等。
最后一行重新测量的 DECam r 星等应为 19.5。默认的 3200–11100 Å 网格覆盖完整的 DECam r 响应。

源光谱尚未计入光纤损失。传给 JUST ETC 时，沿用返回的 ``wave``，
将 ``flux`` 乘一次 10⁻¹⁷ 转为 erg s⁻¹ cm⁻² Å⁻¹。若从其他目录运行，请使用模板的绝对路径。
发射线数据已随 Python 软件包提供。

保留母表中的全部目标
------------------------

继续使用上面的 Python 会话。下例用一条示意拟合结果演示如何回填红移。

.. code-block:: python

    from astropy.table import Table
    from just_specsim.catalog import make_catalog, attach_fits

    targets = Table(dict(TARGETID=[10001, 10002], Z_TRUE=[0.1, 0.2],
                         MR=[-21., -20.], GR=[0.5, 0.6], MAG=[19.5, 20.5],
                         R_EFF=[0.7, 0.4]))
    wave, spectra, truth = make_catalog(targets, seed=1, nproc=1, **options)
    fits = Table(dict(TARGETID=[10001], Z=[0.1002], ZWARN=[0]))
    joined = attach_fits(truth, fits)
    print(joined["TARGETID", "SEED", "STATUS", "FIT_PRESENT", "Z"])

第二个目标缺少拟合结果，其 ``Z`` 带有掩膜，``FIT_PRESENT`` 为假。
若统计这份输入样本的红移恢复率，分母应包含全部输入目标，包括模拟失败和未返回拟合结果的目标。
有拟合记录的目标仍需检查拟合质量和红移偏差。可选的 ``R_EFF`` 列原样保留在真值表中，
SpecSim 不根据它调整源流量。多进程和种子规则见 :doc:`API 说明 <api_zh>`。

模拟一次观测
--------------

在同一环境中安装配套的 ETC。在仓库根目录运行以下命令，对同一目标模拟两次各 900 s 的曝光。

.. code-block:: sh

    python -m pip install "git+https://github.com/JUST-MOS/just_etc.git@v1.2.1"
    python example/simulate_justspecsim_spectrum.py \
      --just-specsim-root . --target-id 10001 \
      --template-file "$PWD/example/DESI_templates/bgs_templates_v2.3.fits" \
      --template-version v2.3 --header-version v2.2 \
      --template-sha256 7b9382e518abbb71bb18b8d9362067031141bd86d6103ab813bb44fdd94652b1 \
      --redshift 0.1 --absolute-magnitude-r -21 --color-gr 0.5 \
      --apparent-magnitude 19.5 --effective-radius 0.7 --exposure-time 900 --exposures 2 \
      --template-seed 1 --noise-seed 42 --output output/mock.fits

也可用 ``--template-dir "$PWD/example/DESI_templates"`` 替换 ``--template-file`` 及其参数，
同时保留 ``--template-version``。ETC 根据观测条件和源尺寸计算入纤比例。
seeing 为 800 nm 处的 FWHM，单位为角秒。天顶角单位为度，有效半径单位为角秒。

本例按目录中 10001 的有效半径 0.7 角秒模拟。默认天顶角约为 33.56°，
对应 JUST ETC v1.2.1 的气团 1.2 参考天空。原示例的 45° 会触发旧天空模型，
可用 ``--zenith-angle 45`` 复现该角度。主头 ``SKYMODEL`` 记录实际使用的天空模型。
模型负值由 ETC 掩蔽，有效零流量保留背景噪声和正逆方差。

默认 ``--spectral-model center``。只有确认输入未含仪器展宽时，才使用
``--spectral-model just_lsf``，以免重复卷积。示例外部模板的原始仪器展宽尚未核实。
星系自身的速度弥散与仪器展宽分开处理。

检查 ``output/mock.fits`` 和 ``output/mock_spectrum.png``。FITS 文件包含 FIBERMAP，
以及 B、R、Z 三臂各自的波长、流量、逆方差和分辨率数组。主头包含以下信息。

* ``BASEFILE``、``BASEVER``、``HDRVER``、``BASEHASH`` 标识模板库文件。``SIMTID`` 标识选中的模板。
* ``SIMMAG`` 是模板原有的 ``DECAM_R``，``OBSMAG`` 是要求的目标视星等。
* ``ROOTSEED`` 是用户传入的模板种子，``SIMSEED`` 由它和 ``TARGETID`` 共同生成。``RNGSEED`` 控制 ETC 噪声实现。
* ``EXPTIME`` 为单次曝光秒数，``NEXP`` 为曝光次数。

另有基于 FastSpecFit 样本的 `冷湖 BGS 红移恢复实验 <https://github.com/JUST-MOS/just_specsim/blob/main/research/lenghu_bgs/README_zh.md>`__。
