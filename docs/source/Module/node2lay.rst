:date: 2026-12-28

.. include:: common_OPTs.rst_


node2lay
========

将节点式模型转换为分层均匀模型


语法
----

**grt node2lay**
|-N|\ *nodes*
|-H|\ *thickness*
[ |-D|\ *depth* ]
[ |-F|\ *radius* ]
[ **-h** ]


描述
----

节点式模型中，每个节点给出某一深度处的介质参数。默认直接按输入深度剖分，
无需指定模型的几何形状。即使使用全球 1D 参考模型，也不会自动展平。

只有指定 |-F| 时，才将输入视为 **球状节点式模型**。
程序先将各节点展平，再对展平后的节点式模型进行剖分，得到水平分层均匀模型。

两种情况下，均将相邻节点之间的深度区间等分为若干层，按深度线性插值得到各层中点的介质参数。

模型写入标准输出。首行以 # 开头，列出各列名称和单位。
首列为 **每层的顶面深度（km）**，从 0 开始。
其余列为该层的介质参数。末行给出底部半空间的顶面深度及介质参数。

.. note::

    同样以深度为首列，**节点式模型** 的每行参数描述该深度处的介质，
    **分层均匀模型** 的每行参数则适用于以该深度为顶面的整层介质。

    例如，相邻两行在 10 km 和 20 km 处给出的 Vp 分别为 6 km/s 和 8 km/s。
    在 15 km 深度处，节点式模型线性插值得到的 Vp 为 7 km/s，分层均匀模型的 Vp 仍为 6 km/s。


必选选项
--------

.. _-N:

**-N**\ *nodes*
    节点文件路径或全球 1D 参考模型名称（**prem**、**ak135**、**ak135f**、**iasp91**，不区分大小写）。

    节点文件每行给出一个深度处的介质参数，统一使用四列或六列::

        Depth(km)    Vp(km/s)    Vs(km/s)    Rho(g/cm^3)    [Qp]   [Qs]

    + **首个节点深度必须为 0 km**，其余节点由浅到深排列。
    + 在 **间断面** 处，同一深度写两行，先写上侧，再写下侧。液固界面必须这样指定。
    + **Qp 和 Qs** 可同时省略。若给出，两者均须为正，液体层（Vs = 0）允许 Qs = 0。

    注释行以 # 开头。

.. _-H:

**-H**\ *thickness*
    最大层厚（km）。程序根据此值分别确定相邻节点间的等分份数。
    同一区间内各层等厚，不同区间的层厚可以不同。
    例如，指定 5 km 时，13 km 的区间等分为 3 层，每层约 4.33 km。


可选选项
--------

.. _-D:

**-D**\ *depth*
    原始输入模型中的截止深度（km）。默认使用整个模型，超过末节点的部分不外推。
    半空间取截止深度处的介质参数，若恰逢间断面则取下侧值。

.. _-F:

**-F**\ *radius*
    将输入视为 **球状节点式模型**，指定球体半径 :math:`R` （km），在剖分前对节点进行展平变换。
    原始输入模型的 **末节点深度不能超过球体半径**。

    若截止深度位于两个节点之间，先在球状节点式模型中线性插值得到截止节点，
    再展平保留的各节点。|-H| 限制 **展平后** 的层厚。

    设节点深度为 :math:`d`，该处半径与球体半径之比为 :math:`\eta=(R-d)/R`。
    展平后的深度、波速和密度（下标 :math:`f`）为

    .. math::

        \begin{aligned}
        d_f     &= -R\ln\eta,             & \rho_f  &= \rho\,\eta^4, \\[6pt]
        V_{P,f} &= \frac{V_P}{\eta},      & V_{S,f} &= \frac{V_S}{\eta}.
        \end{aligned}

    Qp 和 Qs 保持不变。使用输出模型时，震源和接收点深度也应按上式展平。


示例
----

将全球 1D 参考模型 **iasp91** 剖分至 800 km，最大层厚设为 25 km。

.. gmtplot::
    :language: bash
    :show-code: true
    :width: 80%

    grt node2lay -Niasp91 -H25 -D800 > iasp91.mod

    # Mark the 410 and 660 km discontinuities
    cat > depth.txt <<'EOF'
    0   a
    100 a
    200 a
    300 a
    400 f
    410 ag
    500 a
    600 a
    660 ag
    700 a
    800 a
    EOF

    gmt begin iasp91 png
        gmt set MAP_FRAME_TYPE plain MAP_FRAME_PEN 0.8p FONT_ANNOT_PRIMARY 10p FONT_LABEL 12p MAP_GRID_PEN_PRIMARY 0.55p,gray60,-
        gmt basemap -R3/12/0/800 -JX13c/-8c -Bxa1f0.5+l"Velocity (km/s)" -Bycdepth.txt+l"Depth (km)" -BWSen
        gmt plot iasp91.mod -i1,0 -Ay -W1.6p,24/92/157 -l"V@-P@-"
        gmt plot iasp91.mod -i2,0 -Ay -W1.6p,199/84/37 -l"V@-S@-"
        gmt legend -DjTR+w2c+o0.25c
    gmt end
