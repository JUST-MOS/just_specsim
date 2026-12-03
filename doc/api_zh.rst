SpectrumMaker 接口
==================

从 ``just_specsim`` 导入 ``SpectrumMaker``。构造一次即可重复使用模板目录的近邻搜索树，BGS 光谱生成器会在首次调用时加载。

.. code-block:: python

    maker(z, Mr, color, seed=1, nocolorcuts=True, saveto=None)

``z``、``Mr`` 和 ``color`` 可以都取标量，也可以是三个等长的一维数组。``z`` 指定输出红移，``Mr`` 和 ``color`` 按目录中的 r 波段绝对星等及 g−r 颜色匹配最近模板。默认跳过颜色筛选。批量生成时，第 i 个目标使用 ``seed + i`` 作为种子，i 从 0 起算。

返回值依次为 ``wave, flux, meta, objmeta``。

* ``wave`` 为各目标共用的一维观测系波长网格，单位 Å。
* ``flux`` 是观测系流量密度，单位为 10⁻¹⁷ erg s⁻¹ cm⁻² Å⁻¹。单目标形状为 ``(nwave,)``，多目标为 ``(nobj, nwave)``。
* ``meta`` 保存模板和归一化信息，``objmeta`` 保存速度弥散等 BGS 属性。单目标时两者各返回 Astropy 表的一行，多目标时返回整张表。

将 ``saveto`` 设为目录路径会写出 ``spectra.fits``（含 WAVELENGTH 和二维 FLUX）、``meta.fits`` 和 ``objmeta.fits``，同名文件会被覆盖。这三个文件保存进入 ETC 模拟之前的源光谱及元数据。
