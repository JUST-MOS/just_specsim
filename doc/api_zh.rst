BGS 源光谱与目标目录
========================

:doc:`English <api>` · :doc:`运行示例 <guide_zh>`

选择基础模板库
----------------

.. code-block:: python

    from just_specsim import SpectrumMaker

    maker = SpectrumMaker(template_version="v2.3", header_version="v2.2")
    wave, flux, meta, objmeta = maker(
        z=[0.1, 0.2], Mr=[-21., -20.], color=[0.5, 0.6], seed=1,
        target_ids=[10001, 10002], apparent_magnitude=[19.5, 20.5])

构造一次 ``SpectrumMaker`` 即可重复使用 BGS 模板库和近邻搜索树。
以下构造参数均需用关键字传入，默认值为 ``None``。

* ``template_dir`` 指定模板目录。省略时优先使用环境变量 ``DESI_BASIS_TEMPLATES``，
  其次使用源码仓库根目录下的 ``example/DESI_templates``。跨工作目录运行时建议使用绝对路径。
* ``template_file`` 可以是绝对路径或上述目录内的文件名。若同时指定目录和文件，文件须位于该目录内。
  匹配到多个文件时，须明确指定文件或文件名版本。程序不会按修改时间选择。
  选择符号链接时保留链接名及其版本，SHA-256 核验实际文件内容。
* ``template_version`` 用于选择或核对 ``bgs_templates_<version>.fits`` 中的版本。
  ``header_version`` 单独核对 FITS 主头的 ``VERSION``。示例文件的文件名版本为 ``v2.3``，
  主头版本为 ``v2.2``。两者不同会触发警告，指定的值必须分别与对应字段一致。
* ``template_sha256`` 用 64 位十六进制 SHA-256 摘要核对选定文件。
  ``maker.basis`` 的 ``path``、``version``、``header_version`` 和 ``sha256`` 属性记录本次选择。
  若只想核对模板文件，可将相同的选择参数传给
  ``just_specsim.specio.resolve_basis_template("BGS", ...)``，无需加载整套光谱。
* ``wave`` 指定自定义的一维观测系波长网格，单位为 Å，须为正且严格递增。

生成光谱
----------

.. code-block:: text

    maker(z, Mr, color, seed=1, nocolorcuts=True, saveto=None, *,
          target_ids=None, apparent_magnitude=None, mag_filter="decam2014-r")

红移 ``z``、r 波段绝对星等 ``Mr`` 和 g−r 颜色 ``color`` 可全为标量，或全为等长的一维数组。
后两者用于匹配参考红移 z = 0.1 下的最近邻模板。默认跳过 BGS 颜色筛选。

* ``apparent_magnitude`` 可指定统一的总 AB 视星等，也可逐目标给出。
  程序在展宽和重采样后，使用指定的 ``speclite`` 滤光片测量光谱并归一化。
  此模式默认波长范围为 3200–11100 Å，步长 0.2 Å，输出网格须覆盖完整滤光片响应。
  无论采用哪种模式，红移后的模板均须覆盖所选滤光片和输出网格，覆盖不足会触发 ``ValueError``。
* 省略 ``apparent_magnitude`` 时沿用模板原有的 DECam r 视星等，跳过最终的合成测光修正。
  此时若未自定义 ``wave``，则沿用旧版 3600–10000 Å 网格。改用其他滤光片时须指定视星等。
* ``seed`` 为小于 2³² 的非负整数。传入非负且互不重复的 int64 ``target_ids`` 后，
  ``just_specsim.maker.target_seeds(seed, target_ids)`` 使用根种子和每个编号的高、低 32 位
  派生逐目标种子。重新排序或分批不会改变同一目标的随机抽样。
  省略编号时沿用从 0 起算的行号和 ``seed + 行号``，其和也须小于 2³²。
  这种模式下，重排会改变同一目标获得的随机种子。

返回值依次为 ``wave, flux, meta, objmeta``。

* ``wave`` 为各目标共用的观测系波长，单位为 Å。``flux`` 为入纤前的观测系总流量密度，
  单位为 10⁻¹⁷ erg s⁻¹ cm⁻² Å⁻¹。单目标形状为 ``(nwave,)``，多目标为 ``(nobj, nwave)``。
* ``meta`` 与 ``objmeta`` 均含 ``TARGETID``，单目标返回 Astropy 表的一行，多目标返回整张表。
  可将 ``meta`` 中输入的 ``MR_TRUE``、``GR_TRUE`` 与匹配到的 ``MR_MODEL``、``GR_MODEL`` 对照。
  表中还包含 ``TEMPLATEID``、``SEED``、``NATIVE_R``、``MAG``、``MAGFILTER``。
  ``BANDCOV`` 标记输出网格是否覆盖完整滤光片，旧版默认网格的 r 波段值为假。
  显式指定视星等时，``MAGCORR`` 记录最后一步的流量乘法修正因子。
  ``objmeta`` 包含速度弥散及发射线属性。流量缩放保持等值宽度及缺失谱线标记不变。

将 ``saveto`` 设为目录路径会写出 ``spectra.fits``（含 WAVELENGTH 和二维 FLUX）、
``meta.fits`` 和 ``objmeta.fits``，同名文件会被覆盖。

保留母表并回填拟合结果
--------------------------

.. code-block:: python

    from just_specsim.catalog import make_catalog, attach_fits

    wave, flux, truth = make_catalog(targets, seed=1, nproc=1,
                                     template_version="v2.3")
    joined = attach_fits(truth, fits)

``make_catalog(targets, *, seed=1, nproc=1, **maker_options)`` 接受 Astropy 表。
必需列包括互不重复的非负 int64 ``TARGETID``、红移 ``Z_TRUE``、
模板匹配参数 ``MR`` 和 ``GR``，以及 DECam r 总 AB 视星等 ``MAG``。
形态等附加列原样保留，入纤比例由 ETC 计算。其他关键字参数传给 ``SpectrumMaker`` 构造函数。
使用 ``nproc > 1`` 时，请在脚本的 ``if __name__ == "__main__":`` 入口下调用。
各工作进程通过 spawn 启动，分别加载模板库。

返回的 ``flux`` 按输入顺序排列，形状始终为 ``(ntarget, nwave)``。
真值表 ``truth`` 复制母表并新增 ``SEED``、``TEMPLATEID``、``STATUS``、``ERROR``、
``VDISP``（km/s）、``EWHBETA``（静止系 Å）和 ``HBETAFLUX``（erg s⁻¹ cm⁻²）。
请为这些列保留名称。成功行标为 ``STATUS="OK"``。
单目标建模失败时，程序保留该行，标为 ``STATUS="FAILED"``，记录错误，并将光谱填为 NaN。
表结构或模板库配置错误会中止调用。

``attach_fits(truth, fits)`` 按唯一的 ``TARGETID`` 将拟合结果表左连接到真值表。
输出保留全部真值行与原顺序，缺失的拟合值带有掩膜，重名拟合列增加 ``FIT_`` 前缀。
``FIT_PRESENT`` 只标记是否返回拟合记录，拟合质量仍需单独判断。
统计端到端红移恢复率时，分母应包含母表中全部入选目标。
