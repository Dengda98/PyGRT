Compute dynamic solutions (full waves)
==========================================

The main workflow for computing **dynamic full-wave solutions** is shown below:

+ Python

.. mermaid::

    flowchart TB 

        GG(["pygrt.PyModel1D.greenfn()"])
        SS(["pygrt.PyModel1D.syn()"])
        EE(["pygrt.tensor.strain()"])
        DD(["pygrt.tensor.dilatation()"])
        RR(["pygrt.tensor.rotation()"])
        TT(["pygrt.tensor.stress()"])
        SP(["pygrt.tensor.sproj()"])
        CO(["pygrt.tensor.coulomb()"])

        G["Compute Green's Functions
        (and its Spatial Derivatives)"]
        S["Compute displacements with focal mechanism
        (and its Spatial Derivatives)"]
        E["Compute Strain Tensor"]
        D["Compute Dilatation"]
        R["Compute Rotation Tensor"]
        T["Compute Stress Tensor"]
        P["Project Stress Tensor"]
        C["Compute Coulomb Stress"]

        GG --> G
        G --> SS --> S
        S --> EE --> E
        S --> DD --> D
        S --> RR --> R
        S --> TT --> T
        T --> SP --> P
        P --> CO --> C
        
        classDef cmdcls fill:#f9f2d9,stroke:#e8d174,stroke-width:2px,color:#333;
        class GG,SS,EE,DD,RR,TT,SP,CO cmdcls

+ CLI (module name)

.. mermaid::

    flowchart TB 

        GG(["greenfn"])
        SS(["syn"])
        EE(["strain"])
        DD(["dilatation"])
        RR(["rotation"])
        TT(["stress"])
        SP(["sproj"])
        CO(["coulomb"])

        G["Compute Green's Functions
        (and its Spatial Derivatives)"]
        S["Compute displacements with focal mechanism
        (and its Spatial Derivatives)"]
        E["Compute Strain Tensor"]
        D["Compute Dilatation"]
        R["Compute Rotation Tensor"]
        T["Compute Stress Tensor"]
        P["Project Stress Tensor"]
        C["Compute Coulomb Stress"]

        GG --> G
        G --> SS --> S
        S --> EE --> E
        S --> DD --> D
        S --> RR --> R
        S --> TT --> T
        T --> SP --> P
        P --> CO --> C
        
        classDef cmdcls fill:#f9f2d9,stroke:#e8d174,stroke-width:2px,color:#333;
        class GG,SS,EE,DD,RR,TT,SP,CO cmdcls

.. toctree::
   :hidden:
   :maxdepth: 1

   gfunc/gfunc
   syn/syn
   strain_stress/strain_stress
   dynlib/dynlib
   disp_vel/disp_vel
