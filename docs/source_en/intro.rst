Introduction
============

What is **PyGRT**?
------------------

**PyGRT** is a **C/Python** package for simulating **seismic ground motion and static deformation**
in horizontally layered media. **GRT** stands for the **G**\eneralized **R**\eflection-**T**\ransmission coefficient matrix method,
which is one of the core theoretical foundations of the package; **grt** is also the name of the
executable built in C.

**PyGRT** currently supports the following features.

+ **Dynamic full-wave solutions**: dynamic Green's functions and synthetic seismograms
+ **Dynamic surface-wave solutions**: dispersion curves, eigenfunctions, and surface-wave synthesis
+ **Static solutions**: static Green's functions and static displacement fields
+ **Displacement gradients and derived quantities**: strain, dilatation, rotation, stress,
  Coulomb stress changes, and more
+ **Multiple source types**: explosion, single-force, shear, tensile, moment-tensor, and finite-fault sources
+ **Auxiliary modules**: kernels, Lamb's problem, Okada's analytical solution, format conversion,
  ambient-noise simulation, focal mechanism inversion, and more

.. figure:: _static/yaobook_cover.jpg
  :width:  50%
  :align: center
  :target: https://www.ecsponline.com/goods.php?id=235006

  **PyGRT** implements most of the calculations and examples in 《理论地震图方法及其应用》.
  This seismology book was written by Zhenxing Yao
  and Xiaobi Xie, and **PyGRT** has become the open-source package recommended by the book.




Platforms supported by **PyGRT**
--------------------------------
Prebuilt **PyGRT** packages are available for **Windows, Linux, and macOS**.
You can use them without compiling the code. See :doc:`install`.


Features of **PyGRT**
---------------------

1. **The efficiency of C and the convenience of Python**

  + **All complex low-level computations are reimplemented in C** and parallelized with
    `OpenMP <https://www.openmp.org/>`_, greatly improving computational efficiency.

  + The **grt** executable performs the main calculations. The Python interface organizes
    models and output paths, then calls **grt** to compute Green's functions, synthetics, and
    tensors; results are saved as SAC / NetCDF files. With third-party libraries `NumPy
    <https://numpy.org/>`_, `SciPy <https://scipy.org/>`_, and `ObsPy <https://docs.obspy.org/>`_,
    you can read the results and apply operations such as convolution, filtering, integration,
    and differentiation. FFT lengths no longer have to be powers of 2.

2. **The grt command**

  Although the package name starts with **Py**, it also compiles the **grt** executable in C and
  supports command-line invocation. Users can therefore write Python scripts or run **grt** in a
  terminal to perform computations.

3. **Modularity**
  
  + **PyGRT** groups computational and processing functions into modules, each with its own
    source and header files. This makes the code easier to maintain and extend.
  + Like the plotting program |GMT|, **grt** lets you invoke individual modules by name.

4. **Clear Chinese comments**

  I provide clear Chinese comments and formula references for the computation process in the code;
  **the main formula references come from** |yao2026p|. The code generally follows the computational
  logic of the derivations, with appropriate optimizations to keep it readable. If you are interested
  in the implementation, especially when the detailed workflow is unclear, reading the relevant
  **C code** while running the program may provide useful study material. This reflects only my
  limited understanding and is intended as a reference; corrections are welcome.

5. **Optimized computational methods**

  - Wavenumber integration uses a new strategy that combines adaptive sampling and tail correction
    (|dcm2025|, Zhu et al., in preparation). It provides efficient, stable results for a range
    of source and receiver geometries, including large epicentral distances and nearly equal depths.
  - Surface-wave dispersion in models containing low-velocity layers uses an adaptive root-search
    strategy (|ars2026|).

6. **Open, transparent, and continuously maintained**

  **PyGRT** is open source on `GitHub <https://github.com/Dengda98/PyGRT>`_ and will continue to be
  maintained and expanded. Bug reports, feature requests, and contributions are welcome.
  Clone the repository to find all the example scripts in
  `docs/source <https://github.com/Dengda98/PyGRT/tree/main/docs/source>`_.


.. _reference: 

References
----------

If you use **PyGRT** in your research, please cite the following papers:

+ **The PyGRT package.** The package continued to expand during peer review, and its current
  capabilities greatly exceed the scope described in this paper; see this documentation for details.

  Zhu, D., Wang, J., Hao, J., Yao, S., Xu, Y., Xu, T., and Yao, Z. (2025a).
  PyGRT: An Efficient and Integrated Python Package for Computing Synthetic
  Seismograms in a Layered Half-Space Model. Seismological Research Letters, 97(3), 2138–2153.
  doi: `10.1785/0220250057 <https://doi.org/10.1785/0220250057>`_

+ **Direct convergence method**
  
  Zhu, D., Xu, T., Hao, J., and Yao, Z. (2025b). A Direct Convergence Method
  for Computing Synthetic Seismograms for a Layered Half-space with Sources and Receivers at Close Depths.
  Bulletin of the Seismological Society of America, 116(2), 576–588.
  doi: `10.1785/0120250190 <https://doi.org/10.1785/0120250190>`_

+ **Adaptive root-search strategy**

  Zhu, D., Xu, T., Hao, J., and Yao, Z. (2026).
  An Adaptive Strategy for Robust and Efficient Computation of
  Dispersion Curves in a Layered Half-Space. Bulletin of the Seismological Society of America.
  doi: `10.1785/0120260071 <https://doi.org/10.1785/0120260071>`_


If you are interested in the relevant theoretical methods, the following papers and books were
key references during **PyGRT** development:

+ Aki, Keiiti, and Richards P. G. 2009. Quantitative Seismology (2nd edition).

+ Buchen, P. W., and Ben-Hador, R. (1996). Free-mode surface-wave computations.
  Geophysical Journal International, 124(3), 869–887.
  `(link) <https://doi.org/10.1111/j.1365-246X.1996.tb05642.x>`__

+ Hisada, Y. (1995). An efficient method for computing Green's functions for a layered half-space
  with sources and receivers at close depths (part 2).
  Bulletin of the Seismological Society of America, 85(4), 1080–1093.
  `(link) <https://doi.org/10.1785/BSSA0850041080>`__

+ Kennett, B. L. N., and Kerry N. J., 1979. Seismic waves in a stratified half space. Geophysical Journal International, 57(3), 557–583. `(link) <https://academic.oup.com/gji/article/57/3/557/681409>`__

+ Bouchon M. 1981. A simple method to calculate Green's functions for elastic layered media. Bulletin of the Seismological Society of America, 71(4), 959–971. `(link) <https://pubs.geoscienceworld.org/ssa/bssa/article-abstract/71/4/959/102036>`__

+ Yao Z., and Harkrider, D. G. 1983. A generalized refelection-transmission coefficient matrix and discrete wavenumber method for synthetic seismograms. Bulletin of the Seismological Society of America, 73(6), 1685-1699. `(link) <https://pubs.geoscienceworld.org/ssa/bssa/article-abstract/73/6A/1685/118529>`__

+ Chen, X., and Zhang, H., 2001. An Efficient Method for Computing Green’s Functions for a Layered Half-Space at Large Epicentral Distances. Bulletin of the Seismological Society of America, 91(4), 858–869. `(link)  <https://pubs.geoscienceworld.org/ssa/bssa/article-abstract/91/4/858/120625>`__

+ Zhang, H. M., Chen, X. F., and Chang, S. 2003. An efficient numerical method for computing synthetic seismograms for a layered half-space with sources and receivers at close or same depths. Seismic motion, lithospheric structures, earthquake and volcanic sources: The Keiiti Aki volume, 467-486. `(link) <https://link.springer.com/article/10.1007/PL00012546>`__

+ 谢小碧, 姚振兴, 1989. 计算分层介质中位错点源静态位移场的广义反射、透射系数矩阵和离散波数方法[J]. 地球物理学报, 32(3): 270-280. `(link) <http://www.geophy.cn/article/id/cjg_4731>`__

+ 纪晨, 姚振兴, 1995. 区域地震范围的宽频带理论地震图算法研究[J]. 地球物理学报, 38(4): 460-468. `(link) <http://www.geophy.cn/article/id/cjg_4178>`__

+ 张海明 著. 2021. 地震学中的Lamb问题（上）. 科学出版社. `(link) <https://www.ecsponline.com/goods.php?id=212260>`__

+ 张海明, 冯禧 著. 2024. 地震学中的Lamb问题（下）. 科学出版社. `(link) <https://www.ecsponline.com/goods.php?id=224665>`__

+ 姚振兴, 谢小碧 著. 2026. 理论地震图方法及其应用. 科学出版社. `(link) <https://www.ecsponline.com/goods.php?id=235006>`__
