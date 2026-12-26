.. include:: common_OPTs.rst_


rcvfn
=====

Compute receiver functions and free-surface displacement responses for incident plane P or SV waves

Synopsis
--------

**grt rcvfn**
|-M|\ *model*
( |-P|\ *rayp* | |-I|\ *inca*\ [/\ *idx*] )
|-T|\ **P|S**
|-N|\ *nt/dt*\ [**+w**\ *zeta*][**+n**\ *fac*][**+f**]
|-O|\ *outdir*
[ |-A|\ *alp* ]
[ |-E|\ *delay* ]
[ |-W| ]
[ **-s** ]
[ **-h** ]


Description
-----------

The :doc:`rcvfn` module treats the incident wave as a unit plane wave with a specified horizontal ray parameter and computes its P-SV response at the free surface of a one-dimensional horizontally layered half-space.
The wave is incident upward from the bottom half-space of the model or from the model layer specified by |-I|.

By default, only receiver functions are saved; |-W| also saves the Z/R responses to unit incident displacement.
See :doc:`/Formula/others/rcvfn`.

The SAC header *user0* stores the imaginary-frequency coefficient :math:`\omega_I`, and *resp0* stores the horizontal ray parameter *rayp* (s/km).
The Gaussian filter parameter *alp* (Hz) is stored in *resp1*; the incident-wave and output types are stored in *resp2* and *resp3*, respectively.
All these fields are floating-point values.
Incident-wave types 0/1 denote P/SV; output types 0/1/2 denote the receiver-function ratio/vertical displacement/radial displacement.


Required Arguments
------------------

.. include:: explain_-M.rst_

.. _-P:

**-P**\ *rayp*
    Set the horizontal ray parameter directly, in s/km. It must be nonnegative; 0 denotes vertical incidence. Mutually exclusive with |-I|.
    For incident-wave velocity :math:`V` and incidence angle :math:`\theta` measured from vertical,
    :math:`\mathit{rayp}=\sin\theta/V`. The incident-wave type is specified by **-T**.

.. _-I:

**-I**\ *inca*\ [/\ *idx*]
    Set the horizontal ray parameter via the incidence angle, in degrees, in the range :math:`[0,90)`.
    *idx* is the layer index counted upward from the model bottom: *idx=0* denotes the bottom half-space, ``idx=1`` the layer above it, and so on; the default is ``idx=0``.
    The program converts the angle using the incident-wave velocity of the selected layer and :math:`\mathit{rayp}=\sin\theta/V`, then truncates the model at that incident layer.
    Mutually exclusive with **-P**.

.. _-T:

**-T**\ **P|S**
    Select the incident-wave type. ``P`` denotes a P wave and ``S`` an SV wave; ``S`` does not denote an SH wave in this module.

.. include:: explain_-Nnt.rst_

.. include:: explain_-O.rst_


Optional Arguments
------------------

.. _-A:

**-A**\ *alp*
    Set the Gaussian low-pass filter parameter *alp*, in Hz; the default is 1.0. The frequency-domain filter is

    .. math::

        H(f)=\exp\left[-\left(\frac{\pi f}{\mathit{alp}}\right)^2\right]

    with a characteristic corner frequency of approximately :math:`\mathit{alp}/\pi`.

.. _-E:

**-E**\ *delay*
    Add an extra delay, in s. **The program automatically provides some delay internally**;
    set this option only when a longer lead-in time is needed.
    For S-wave incidence in particular, adequate time windows are needed both before and after the S arrival to prevent aliasing; adjust |-N| and |-E| accordingly.

.. _-W:

**-W**
    In addition to receiver functions, output the vertical and radial responses to unit incident displacement.

.. include:: explain_-silent.rst_

.. include:: explain_-h.rst_

Examples
--------

+ :doc:`/Tutorial/receiver_function/rcvfn`
