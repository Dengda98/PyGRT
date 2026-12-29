Preparation
===========

After completing :doc:`/install`, first create a model file describing the subsurface medium.
If the calculation involves finite faults, also prepare a finite-fault file as described below.


Create a model file
-------------------

.. figure:: mod.svg
   :align: center

   Schematic of a one-dimensional layered model, where :math:`z_S` is the source layer
   and :math:`z_R` is the receiver layer

Here and throughout this guide, the **CLI** tab shows how to use the :command:`grt` command.

.. tabs:: 

    .. tab:: CLI

        **PyGRT** defines the physical properties of each model layer in the following
        free format, with columns separated by spaces
        (the last two columns, Qp and Qs, may be omitted together to neglect attenuation).
        Currently, only dynamic full-wave solutions and receiver functions support attenuation;
        other modules ignore these two columns.

        .. code-block:: text

            Thickness(km)    Vp(km/s)    Vs(km/s)   Rho(g/cm^3)   [Qp]   [Qs]

        
        For example, the :file:`milrow` model (assuming the text file is named `milrow`):

        .. literalinclude:: dynamic/gfunc/milrow
            :language: text
        

    .. tab:: Python

        The model format is the same as in C. In Python, pass the model file path via
        ``modelpath=`` (when computing Green's functions, also specify ``grn=`` or ``stgrn=``).

        .. literalinclude:: dynamic/gfunc/run.py
            :language: python
            :start-after: START BUILD MODEL
            :end-before: END BUILD MODEL


.. note::

    By default, the final row represents the bottom half-space, and its thickness is not used
    in the calculation. To change the boundary conditions, see :doc:`/Advanced/boundary/boundary`.

.. note::

    Setting Vs to 0 indicates a fluid layer.


.. _finite-fault-file:

Create a finite-fault file
--------------------------

Once you are familiar with the basics of point-source calculations in **PyGRT**,
you can start learning how to pass **finite faults** to the program.

**PyGRT** uses the |sCoulomb| (*simplified Coulomb*) format to describe finite faults:
from a complete input file for the `Coulomb program <https://pubs.usgs.gov/of/2011/1060/>`_,
**retain only the fault section, without information from any other sections.**
Thus, if you already have a complete Coulomb input file, simply extract its fault headers and data.
The same format can describe source faults and receiver faults; both CLI and Python accept a file path.

The following sections summarize the |sCoulomb| format for quick reference.

Headers and data columns
~~~~~~~~~~~~~~~~~~~~~~~~

The first two lines are headers, followed by one fault record per line, with whitespace-separated
columns. The first line starts with **#**, followed by 10 data-column labels;
the second line is a placeholder header. Each record contains 11 numerical columns:

.. code-block:: text

    #    X-start  Y-start  X-fin  Y-fin  Kode  value1  value2  dip  top  bot
    ---  -------  -------  -----  -----  ----  ------  ------  ---  ---  ---
    1    0.0      0.0      0.0    2.0    100   0.0     1.0     60   1.0  3.0

* Column 1 is a placeholder: simply fill it with **1** in every record; it is not used in calculations
* Columns 2–5 give the start **(X-start, Y-start)** and end **(X-fin, Y-fin)** of the fault's top edge, in km
* Column 6, *Kode*, determines the source type; the meanings of columns 7 and 8, *value1* and *value2*, are listed below
* Column 9, *dip*, is the dip angle in °; the header may also read **dip angle**, but the data still occupy only one column
* Columns 10 and 11, *top* and *bot*, are the depths of the top and bottom of the fault, in km

**X is eastward, Y is northward, depth is positive downward, and all source and receiver positions
share a single horizontal origin.**
Note that the grid options **-X/-Y** for static synthesis and the :doc:`/Module/okada` module
are northward and eastward, respectively, opposite to the X/Y naming in the fault file.

The direction from the start to the end of the top edge defines positive strike. The two points
must not coincide, and the fault dips to the right of the strike direction.
The dip must lie within (0, 90]°, and the bottom depth must exceed the top depth;
point-source records must also satisfy these geometric requirements.

Source types and slip
~~~~~~~~~~~~~~~~~~~~~

The **Kode** value determines the meanings of columns 7 and 8 in the corresponding fault record:

.. list-table:: Meanings of columns 7 and 8 in component format
    :header-rows: 1
    :widths: 10 30 25 25 10

    * - Kode
      - Source type
      - value1
      - value2
      - Units
    * - 100
      - Rectangular shear fault
      - Right-lateral slip
      - Thrust slip
      - m
    * - 200
      - Rectangular shear/tensile fault
      - Right-lateral slip
      - Tensile opening
      - m
    * - 300
      - Rectangular tensile/shear fault
      - Tensile opening
      - Thrust slip
      - m
    * - 400
      - Point double-couple source at the fault-plane center
      - Right-lateral potency
      - Thrust potency
      - m\ :sup:`3`
    * - 500
      - Point tensile/inflation source at the fault-plane center
      - Tensile potency
      - Inflation potency
      - m\ :sup:`3`

Shear slip may be negative, indicating slip in the opposite direction.

Alternatively, the **rake/net-slip** format can be used, supported only for **Kode=100**:
**the column 7 label in the first line must then be exactly the lowercase word rake**.
Columns 7 and 8 give the rake (°) and net slip (m), respectively.
Rake must lie within [-180, 180]°: 0° is left-lateral, ±180° is right-lateral,
90° is thrust slip, and −90° is normal-fault slip.
For example, the thrust fault above can also be written as:

.. code-block:: text

    #    X-start  Y-start  X-fin  Y-fin  Kode  rake  net-slip  dip  top  bot
    ---  -------  -------  -----  -----  ----  ----  --------  ---  ---  ---
    1    0.0      0.0      0.0    2.0    100   90.0  1.0       60   1.0  3.0

Except for the initial **#** on the first line and the **rake** identifier in column 7,
header text does not determine column meanings; data columns must still follow the fixed order above.
The filename extension is not used to identify the format; *.inp* is commonly used for component
format and *.inr* for rake/net-slip format.

For receiver faults, only **Kode=100** is supported. Slip is not used in displacement calculations,
but the geometry and rake are saved with the results for subsequent stress projection.
In component format, rake is determined from the right-lateral and thrust components and is undefined
when both are zero. To specify only the receiver rake, use **rake** format with zero net slip.
If rake is undefined, it must be supplied during subsequent stress projection.

Per-record time functions (dynamic synthesis)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

When using the :doc:`/Module/syn` or :doc:`/Module/lamb` module,
a complete **-D** option may be appended to each record; see the **-D** description
in the corresponding module for the syntax.
For example, the following three thrust faults use different asymmetric cosine time functions,
with delays of 0, 1.5, and 3.0 s, respectively:

.. code-block:: text

    #    X-start  Y-start  X-fin  Y-fin  Kode  rake  net-slip  dip  top  bot
    ---  -------  -------  -----  -----  ----  ----  --------  ---  ---  ---
    1    0.0      0.0      0.0    2.0    100   90.0  1.0       60   1.0  3.0  -Dc/1.5/2.5+d0.0
    1    0.0      2.0      0.0    4.0    100   90.0  0.8       60   1.0  3.0  -Dc/1.0/2.0+d1.5
    1    0.0      4.0      0.0    6.0    100   90.0  1.2       60   1.0  3.0  -Dc/0.5/1.5+d3.0

* All subsources subdivided from the same record share its time function and delay;
  to use different rupture delays, first generate a per-line subfault file with
  the :doc:`/Module/faultdiv` module
* If neither a global **-D** nor the Python *time_function* parameter is set, time functions
  must be specified for all records or omitted for all records. If all are omitted, an impulse
  is used; the time function must be the last field on the line, with no comments after it
* For a custom time function (**-D0/file**), PyGRT resolves relative paths from the
  directory containing the fault file
* A global **-D** or *time_function* overrides the time functions and delays for all records
  in the file; static synthesis ignores these fields
