Compute dynamic solutions (surface waves)
===========================================

The main workflow for computing **dynamic surface-wave solutions** is shown below.
Note that after the :doc:`/Module/modsum` module computes surface-wave Green's functions
for different sources, the remaining steps, including displacement and stress synthesis,
use the same workflow and modules as in :doc:`/Tutorial/dynamic/index`.

For the basic theory of surface-wave calculations, see |yao2026p|;
it is not discussed further here.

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
