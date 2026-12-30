
Module reference
################

This reference describes the options for each :command:`grt` module and includes usage examples.

**Dynamic solutions**

+ *Full-wave solutions* (wavenumber integration)

.. grid:: 3
    :gutter: 0

    .. grid-item::
        :columns: 3

    .. grid-item::
        :columns: 5

        .. container:: small-mermaid

            .. mermaid::

                flowchart LR 

                GG(["greenfn"])
                SS(["syn"])
                EE(["strain"])
                DD(["dilatation"])
                RR(["rotation"])
                TT(["stress"])

                GG --> SS
                SS --> EE
                SS --> DD
                SS --> RR
                SS --> TT
                TT --> SP(["sproj"]) --> CO(["coulomb"])
                
                classDef cmdcls fill:#f9f2d9,stroke:#e8d174,stroke-width:2px,color:#333;
                class GG,SS,EE,DD,RR,TT,SP,CO cmdcls

    .. grid-item::
        :columns: 2
        :child-direction: column
        :child-align: center

        - :doc:`greenfn`
        - :doc:`syn`
        - :doc:`strain`
        - :doc:`dilatation`
        - :doc:`stress`
        - :doc:`sproj`
        - :doc:`coulomb`
        - :doc:`rotation`
        - :doc:`kernel`
    

+ *Surface-wave solutions* (modal summation)

.. grid:: 3
    :gutter: 0
    
    .. grid-item::
        :columns: 2

    .. grid-item::
        :columns: 7

        .. container:: small-mermaid

            .. mermaid::

                flowchart LR 

                VV(["eigenv"])
                FN(["eigenfn"])
                MS(["modsum"])
                SS(["syn"])
                EE(["strain"])
                DD(["dilatation"])
                RR(["rotation"])
                TT(["stress"])

                VV --> FN
                VV --> MS
                MS --> SS
                SS --> EE
                SS --> DD
                SS --> RR
                SS --> TT
                TT --> SP(["sproj"]) --> CO(["coulomb"])
                
                classDef cmdcls1 fill:#A1E3F9,stroke:#006BFF,stroke-width:2px,color:#333;
                classDef cmdcls2 fill:#f9f2d9,stroke:#e8d174,stroke-width:2px,color:#333;
                class VV,FN,MS cmdcls1 
                class SS,EE,DD,RR,TT,SP,CO cmdcls2

    .. grid-item::
        :columns: 2
        :child-direction: column
        :child-align: center

        - :doc:`eigenv`
        - :doc:`eigenfn`
        - :doc:`modsum`


**Static solutions**

.. grid:: 3
    :gutter: 0

    .. grid-item::
        :columns: 1

    .. grid-item::
        :columns: 9

        .. container:: small-mermaid

            .. mermaid::

                flowchart LR 

                GG(["static_greenfn"])
                SS(["static_syn"])
                EE(["static_strain"])
                DD(["static_dilatation"])
                RR(["static_rotation"])
                TT(["static_stress"])
                SP(["static_sproj"])
                CO(["static_coulomb"])

                GG --> SS
                SS --> EE
                SS --> DD
                SS --> RR
                SS --> TT
                TT --> SP
                SP --> CO
                
                classDef cmdcls fill:#FBE8CE,stroke:#BFA28C,stroke-width:2px,color:#333;
                class GG,SS,EE,DD,RR,TT,SP,CO cmdcls

    .. grid-item::
        :columns: 2
        :child-direction: column
        :child-align: center

        - :doc:`static_greenfn`
        - :doc:`static_syn`
        - :doc:`static_strain`
        - :doc:`static_dilatation`
        - :doc:`static_stress`
        - :doc:`static_rotation`
        - :doc:`static_sproj`
        - :doc:`static_coulomb`


**Auxiliary modules**

.. hlist::
    :columns: 4

    - :doc:`disp2asc`
    - :doc:`sac2asc`
    - :doc:`ker2asc`
    - :doc:`node2lay`
    - :doc:`travt`
    - :doc:`lamb1`
    - :doc:`lamb2`
    - :doc:`lamb3`
    - :doc:`lamb`
    - :doc:`okada`
    - :doc:`xy2geo`
    - :doc:`geo2xy`
    - :doc:`rcvfn`
    - :doc:`faultconvert`
    - :doc:`faultdiv`
    - :doc:`fault2nc`
    - :doc:`synnoise`
    - :doc:`gcap`

.. toctree::
    :maxdepth: 1
    :hidden:

    greenfn
    syn
    strain
    dilatation
    stress
    rotation
    sproj
    coulomb
    kernel
    eigenv
    eigenfn
    modsum
    synnoise
    gcap
    static_greenfn
    static_syn
    static_strain
    static_dilatation
    static_stress
    static_rotation
    static_sproj
    static_coulomb
    disp2asc
    sac2asc
    ker2asc
    node2lay
    travt
    lamb1
    lamb2
    lamb3
    lamb
    okada
    xy2geo
    geo2xy
    rcvfn
    faultconvert
    faultdiv
    fault2nc
