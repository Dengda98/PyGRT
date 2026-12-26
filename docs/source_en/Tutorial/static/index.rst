Compute static solutions
========================

The main workflow for computing **static solutions** is shown below:

+ Python

.. mermaid::

    flowchart TB 

        GG(["pygrt.PyModel1D.static_greenfn()"])
        SS(["pygrt.PyModel1D.static_syn()"])
        EE(["pygrt.tensor.static_strain()"])
        DD(["pygrt.tensor.static_dilatation()"])
        RR(["pygrt.tensor.static_rotation()"])
        TT(["pygrt.tensor.static_stress()"])
        SP(["pygrt.tensor.static_sproj()"])
        CO(["pygrt.tensor.static_coulomb()"])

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
        
        classDef cmdcls fill:#FBE8CE,stroke:#BFA28C,stroke-width:2px,color:#333;
        class GG,SS,EE,DD,RR,TT,SP,CO cmdcls

+ CLI (module name)

.. mermaid::

    flowchart TB 

        GG(["static_greenfn"])
        SS(["static_syn"])
        EE(["static_strain"])
        DD(["static_dilatation"])
        RR(["static_rotation"])
        TT(["static_stress"])
        SP(["static_sproj"])
        CO(["static_coulomb"])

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
        
        classDef cmdcls fill:#FBE8CE,stroke:#BFA28C,stroke-width:2px,color:#333;
        class GG,SS,EE,DD,RR,TT,SP,CO cmdcls

.. toctree::
   :hidden:
   :maxdepth: 1

   static_gfunc/static_gfunc
   static_syn/static_syn
   static_strain_stress/static_strain_stress
   stlib/stlib
