Lamb's problem
==============

Professor Haiming Zhang of Peking University gives a detailed treatment of
three kinds of Lamb's problem in his two-volume work **《地震学中的 Lamb 问题》上下两册**.
The first volume covers frequency-domain solutions and the second covers time-domain
solutions. We give only a brief overview here and highly recommend Professor Zhang's
books (|zhang2021|, |zhang2024|) for the full treatment.

.. grid:: 2

    .. grid-item::

        .. figure:: /_static/zhangbook_1_cover.jpg
            :width: 90%
            :align: center
            :alt: Cover of 《地震学中的 Lamb 问题（上）》
            :target: https://www.ecsponline.com/goods.php?id=212260

            《地震学中的 Lamb 问题（上）》

    .. grid-item::

        .. figure:: /_static/zhangbook_2_cover.jpg
            :width: 90%
            :align: center
            :alt: Cover of 《地震学中的 Lamb 问题（下）》
            :target: https://www.ecsponline.com/goods.php?id=224665

            《地震学中的 Lamb 问题（下）》

Thanks to the detailed derivations in the books, I followed Volume II to
**implement generalized closed-form time-domain solutions for all three kinds of
Lamb's problem, including the moving-source case for Lamb's problem of the first kind**.
The following sections briefly demonstrate their use and plotting,
reproducing some results from the books and comparing them with the
frequency-domain solutions.

.. toctree::
   :maxdepth: 1

   lamb1/lamb1
   lamb2/lamb2
   lamb3/lamb3
   lamb/lamb

.. note::

    The :doc:`/Module/lamb1`, :doc:`/Module/lamb2`, and :doc:`/Module/lamb3`
    modules **take dimensionless time as input, and output dimensionless
    displacement convolved with a step function.** When you use **-C** in the
    :doc:`/Module/lamb1` module to solve Lamb's problem of the first kind with a moving source,
    the output displacement is not convolved with a step function.

    + **Dimensionless time** :math:`\bar{t} = \dfrac{t}{T_S} = \dfrac{t}{r/\beta} = \dfrac{\beta t}{r}`,
      where :math:`T_S = \dfrac{r}{\beta}` is the S-wave travel-time scale, and
      :math:`r` is the straight-line distance between the source and receiver,
      not the horizontal epicentral distance
    + **Dimensionless displacement** :math:`\bar{\mathbf{G}}^H = \pi^2 \mu r \mathbf{G}^H`,
      where the superscript :math:`H` indicates convolution with a step function,
      here and below
    + **Dimensionless spatial derivatives**
      :math:`\bar{\mathbf{G}}^H_{,k'}=\pi^2\mu r^2\mathbf{G}^H_{,k'}` and
      :math:`\bar{\mathbf{G}}^H_{,k}=\pi^2\mu r^2\mathbf{G}^H_{,k}`
    + **Dimensionless second mixed derivative** :math:`\bar{\mathbf{G}}^H_{,k,k'}=\pi^2\mu r^3\mathbf{G}^H_{,k,k'}`

.. note::

    **If you use the relevant functions, please also cite:**

    + Feng, X., Zhang, H., 2018. Exact closed-form solutions for lamb’s problem. Geophys. J. Int. 214, 444–459. https://doi.org/10.1093/gji/ggy131
    + Feng, X., Zhang, H., 2020. Exact closed-form solutions for Lamb's problem—II: a moving
      point load. *Geophys. J. Int.* 223, 1446–1459. https://doi.org/10.1093/gji/ggaa380
    + Feng, X., Zhang, H., 2021. Exact closed-form solutions for lamb’s problem—III: the case for buried source and receiver. Geophys. J. Int. 224, 517–532. https://doi.org/10.1093/gji/ggaa485
    + 张海明，冯禧，2024. 地震学中的Lamb问题（下）[M]. 北京：科学出版社.
