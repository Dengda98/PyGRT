:author: 朱邓达
:date: 2026-05-19

计算动态解（面波解）
=====================

计算 **动态面波解** 的主要计算流程如下。其中值得注意的是，
在经过 :doc:`/Module/modsum` 模块计算得到不同震源的面波格林函数后，
后续的合成位移/应力等流程完全和 :doc:`/Tutorial/dynamic/index` 是一样的，共享计算模块。

关于面波计算的基本理论详见 |yao2026p| ，这里不再做过多介绍。

+ Python

.. mermaid::

    flowchart TB 

        VV(["pygrt.PyModel1D.eigenv()"])
        FN(["pygrt.PyModel1D.eigenfn()"])
        MS(["pygrt.PyModel1D.modsum()"])
        SS(["pygrt.PyModel1D.syn()"])
        EE(["pygrt.tensor.strain()"])
        DD(["pygrt.tensor.dilatation()"])
        RR(["pygrt.tensor.rotation()"])
        TT(["pygrt.tensor.stress()"])

        V["Compute Dispersion Curves"]
        F["Compute Eigenfunctions, Energy Integrals,
           Group Velocity and Dispersion Sensitivity"]
        M["Compute Surface-wave Green's Functions (and its Spatial Derivatives)"]

        VV --> V
        V --> FN --> F
        V --> MS --> M
        M --> SS
        SS --> EE
        SS --> DD
        SS --> RR
        SS --> TT
        TT --> SP(["pygrt.tensor.sproj()"])
        SP --> CO(["pygrt.tensor.coulomb()"])
        
        classDef cmdcls1 fill:#A1E3F9,stroke:#006BFF,stroke-width:2px,color:#333;
        classDef cmdcls2 fill:#f9f2d9,stroke:#e8d174,stroke-width:2px,color:#333;
        class VV,FN,MS cmdcls1 
        class SS,EE,DD,RR,TT,SP,CO cmdcls2

+ CLI (module name)

.. mermaid::

    flowchart TB 

        VV(["eigenv"])
        FN(["eigenfn"])
        MS(["modsum"])
        SS(["syn"])
        EE(["strain"])
        DD(["dilatation"])
        RR(["rotation"])
        TT(["stress"])

        V["Compute Dispersion Curves"]
        F["Compute Eigenfunctions, Energy Integrals,
           Group Velocity and Dispersion Sensitivity"]
        M["Compute Surface-wave Green's Functions (and its Spatial Derivatives)"]

        VV --> V
        V --> FN --> F
        V --> MS --> M
        M --> SS
        SS --> EE
        SS --> DD
        SS --> RR
        SS --> TT
        TT --> SP(["sproj"])
        SP --> CO(["coulomb"])
        
        classDef cmdcls1 fill:#A1E3F9,stroke:#006BFF,stroke-width:2px,color:#333;
        classDef cmdcls2 fill:#f9f2d9,stroke:#e8d174,stroke-width:2px,color:#333;
        class VV,FN,MS cmdcls1 
        class SS,EE,DD,RR,TT,SP,CO cmdcls2


.. toctree::
   :hidden:
   :maxdepth: 1

   eigenvalue/eigenvalue
   eigenfunction/eigenfunction
   surface_wave/surface_wave
   modlib/modlib
