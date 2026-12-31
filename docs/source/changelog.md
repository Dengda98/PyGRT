Changelog
====================

## PyGRT v0.21.1

This release introduces two new auxiliary modules and adds English documentation.

### New Features and Improvements

- **Focal mechanism inversion:** The new `gcap` module implements the Cut and Paste (CAP) algorithm for double-couple focal mechanism inversion from regional seismograms.
- **Model conversion:** The new `node2lay` module converts depth-node models into homogeneous layered models, with optional Earth flattening.
- **Documentation:** The documentation is now available in both [English](https://pygrt.readthedocs.io/latest/en/) and [Chinese](https://pygrt.readthedocs.io/latest/zh-cn/).

### Bug Fixes

- Fixed the application of the Ricker wavelet as a zero-phase receiver filter in `syn`.
- Fixed the static kernel calculation for models with two rigid boundaries and improved the handling of adaptive integration limits.

### Pull requests
* REFAC: unify 2x2 and 3x3 complex matrix operations by [@Dengda98](https://github.com/Dengda98) in [#469](https://github.com/Dengda98/PyGRT/pull/469)
* REFAC: remove legacy algorithms and WITH_BAK build support by [@Dengda98](https://github.com/Dengda98) in [#470](https://github.com/Dengda98/PyGRT/pull/470)
* DOC: add English documentation and build both languages on Read the Docs by [@Dengda98](https://github.com/Dengda98) in [#472](https://github.com/Dengda98/PyGRT/pull/472)
* DOC: translate example script comments and docstrings into English by [@Dengda98](https://github.com/Dengda98) in [#473](https://github.com/Dengda98/PyGRT/pull/473)
* FIX: apply the Ricker wavelet as a zero-phase receiver filter in syn by [@Dengda98](https://github.com/Dengda98) in [#475](https://github.com/Dengda98/PyGRT/pull/475)
* FIX: preserve complex values in the static kernel and handle adaptive refinement limits by [@Dengda98](https://github.com/Dengda98) in [#476](https://github.com/Dengda98/PyGRT/pull/476)
* FEAT: add node2lay to convert depth nodes into homogeneous layers by [@Dengda98](https://github.com/Dengda98) in [#477](https://github.com/Dengda98/PyGRT/pull/477)
* FEAT: add gcap for double-couple focal mechanism inversion from regional seismograms by [@Dengda98](https://github.com/Dengda98) in [#478](https://github.com/Dengda98/PyGRT/pull/478)


**Full Changelog**: [v0.21.0...v0.21.1](https://github.com/Dengda98/PyGRT/compare/v0.21.0...v0.21.1)

## PyGRT v0.21.0

 This release introduces a **new adaptive wavenumber integration method** and brings substantial improvements to **numerical stability and computational efficiency** across dynamic, static, and surface-wave calculations.

 **We strongly recommend that all users upgrade to this version!** Existing scripts may require minor updates due to changes in the integration options.


```bash
pip install --upgrade pygrt-kit
```


###  New Features and Improvements

- **Adaptive wavenumber integration:** A unified adaptive integration method is now used for both dynamic and static Green’s functions. It efficiently handles large epicentral distances and improves convergence when sources and receivers are at similar or identical depths. Multiple epicentral distances can share the same kernel samples, further improving computational efficiency. **In most cases, the default settings are sufficient without additional tuning.**
- **Numerical stability:** The dynamic reflection and transmission matrices have been reformulated using a displacement-based representation. This substantially improves numerical stability at large horizontal slownesses and near critical angles, particularly for models containing thin layers.
- **Surface waves:** Optimized the computation of eigenfunctions, energy integrals, and modal summation for better performance. Rayleigh and Love wave eigenfunctions are now consistently normalized, allowing direct amplitude comparisons across different modes and frequencies.

Additionally, two new modules, `dilatation` and `static_dilatation`, are available for computing dynamic and static volumetric strain, respectively.

###  Bug Fixes and Breaking Changes

- **Static synthesis:** Fixed incorrect ZRT displacement derivatives when interpolating static Green’s functions between sampled epicentral distances.
- **Okada solution:** Fixed the source strength scaling for tensile point sources.
- **Integration options:** The previous integration and convergence methods have been replaced by the new adaptive scheme. Manual selection of integration and convergence methods is no longer necessary.

   **The following options have been removed from `greenfn` and `static_greenfn`:**
  - **CLI:** `-L`, `-C`, and the `+f` modifier of `-K`.
  - **Python:** `Length`, `filonLength`, `safilonTol`, `filonCut`, `converg_method`, and `use_kmax_ref`.

  The new `-A` option (`atol` in Python) controls the adaptive sampling tolerance. We recommend starting with the default values.

See the updated [documentation](https://pygrt.readthedocs.io/zh-cn/latest/) for details.

### Pull requests
* FEAT: introduce adaptive wavenumber integration and displacement-based RT matrix recursion by [@Dengda98](https://github.com/Dengda98) in [#461](https://github.com/Dengda98/PyGRT/pull/461)
* REFAC: simplify grid loops, unify FFT upsampling and improve plot layouts by [@Dengda98](https://github.com/Dengda98) in [#462](https://github.com/Dengda98/PyGRT/pull/462)
* FIX: correct ZRT displacement derivatives during static Green's function interpolation by [@Dengda98](https://github.com/Dengda98) in [#464](https://github.com/Dengda98/PyGRT/pull/464)
* FEAT: add dynamic and static dilatation and share tensor calculations by [@Dengda98](https://github.com/Dengda98) in [#463](https://github.com/Dengda98/PyGRT/pull/463)
* DOC: show creation and last update dates beside page titles by [@Dengda98](https://github.com/Dengda98) in [#465](https://github.com/Dengda98/PyGRT/pull/465)
* REFAC: normalize solid source coefficients and stabilize displacement-based RT propagation by [@Dengda98](https://github.com/Dengda98) in [#466](https://github.com/Dengda98/PyGRT/pull/466)
* FIX: correct tensile point-source potency in the Okada module by [@Dengda98](https://github.com/Dengda98) in [#468](https://github.com/Dengda98/PyGRT/pull/468)
* DOC: simplify the displacement derivative comparison in gallery example 2 by [@Dengda98](https://github.com/Dengda98) in [#467](https://github.com/Dengda98/PyGRT/pull/467)


**Full Changelog**: [v0.20.0...v0.21.0](https://github.com/Dengda98/PyGRT/compare/v0.20.0...v0.21.0)

## PyGRT v0.20.0

This release introduces a **semi-analytical convergence method for wavenumber integration** and extends **surface-wave calculations to more general layered models**.

### New Features and Improvements

- **Wavenumber integration:** Introduce a Semi-Analytical Method (SAM) based on Hisada (1995) to improve convergence when sources and receivers are at similar or identical depths. SAM can be combined with numerical convergence methods for both dynamic and static solutions.
- **Numerical stability:** Improve calculations at low frequencies, large slownesses, zero wavenumber and zero epicentral distance.
- **Surface waves:** Extend the Fast Delta Matrix method to models containing fluid layers. Support free, rigid and half-space boundary conditions for dispersion, eigenfunction and surface-wave synthesis calculations.
- **Frequency tapering:** Add configurable zero-phase cosine tapers to `greenfn` and `modsum` to reduce waveform ringing.

### Important Changes

- The default convergence method is now `S1+DCM`.
- A high-frequency cosine taper covering 5% of the selected bandwidth is enabled by default. Set `taper_high=0` in Python to disable it.
- Low-frequency components are no longer automatically skipped. The `keepAllFreq` (`-N+a`) and `keps` (`-K+e`) options have been removed.

See the updated [documentation](https://pygrt.readthedocs.io/zh-cn/latest/) (Chinese) for details.

### Pull requests
* FEAT: support free/rigid/halfspace boundary for surface wave synthesis by [@Dengda98](https://github.com/Dengda98) in [#451](https://github.com/Dengda98/PyGRT/pull/451)
* FEAT: extend Fast Delta Matrix to surface-wave models with fluid layers by [@Dengda98](https://github.com/Dengda98) in [#452](https://github.com/Dengda98/PyGRT/pull/452)
* DOC: add ocean-model surface-wave gallery example (ex27) by [@Dengda98](https://github.com/Dengda98) in [#453](https://github.com/Dengda98/PyGRT/pull/453)
* REFAC: Improve k=0 handling and numerical integration for dynamic and static Green's functions by [@Dengda98](https://github.com/Dengda98) in [#454](https://github.com/Dengda98/PyGRT/pull/454)
* FIX: Stabilize dynamic P-SV kernels at large slowness and remove low-frequency skipping by [@Dengda98](https://github.com/Dengda98) in [#455](https://github.com/Dengda98/PyGRT/pull/455)
* FEAT: add a semi-analytical convergence method and improve wavenumber integration by [@Dengda98](https://github.com/Dengda98) in [#458](https://github.com/Dengda98/PyGRT/pull/458)
* FEAT: add zero-phase cosine tapers to greenfn and modsum by [@Dengda98](https://github.com/Dengda98) in [#459](https://github.com/Dengda98/PyGRT/pull/459)
* FIX: Correct group velocity kernels, Love wave modes and modsum travel times by [@Dengda98](https://github.com/Dengda98) in [#460](https://github.com/Dengda98/PyGRT/pull/460)


**Full Changelog**: [v0.19.1...v0.20.0](https://github.com/Dengda98/PyGRT/compare/v0.19.1...v0.20.0)

## PyGRT v0.19.1

### Big Improvements on Surface-wave Dispersion Calculation!

- `eigenv` now uses the **Fast Delta Matrix method** by default for Rayleigh and Love waves in all-solid layered models. Models with fluid layers automatically use the GRT method, which can also be selected with `-G`.
- New C APIs expose dispersion and eigenfunction calculations. `eigenfn` can recompute at shifted frequencies to estimate group-velocity sensitivity kernels.
- `synnoise` accepts a geographic reference point (`-R` in the CLI, `lat0` and `lon0` in Python) and writes station latitude and longitude to the SAC headers.
- Gallery example 07 now compares full-wave and Rayleigh-wave synthetic records in a thin-layer model.

### Pull requests
* FEAT: expose modal C APIs and shifted-frequency group kernels by [@Dengda98](https://github.com/Dengda98) in [#446](https://github.com/Dengda98/PyGRT/pull/446)
* FEAT: use Fast Delta Matrix for surface-wave dispersion in solid models by [@Dengda98](https://github.com/Dengda98) in [#447](https://github.com/Dengda98/PyGRT/pull/447)
* DOC: add Rayleigh-wave records to gallery example ex07 by [@Dengda98](https://github.com/Dengda98) in [#448](https://github.com/Dengda98/PyGRT/pull/448)
* REFAC: share model depth gaps and separate SAFIM sampling from DCM by [@Dengda98](https://github.com/Dengda98) in [#449](https://github.com/Dengda98/PyGRT/pull/449)
* FEAT: add reference point lat0/lon0 for `synnoise` by [@Dengda98](https://github.com/Dengda98) in [#450](https://github.com/Dengda98/PyGRT/pull/450)


**Full Changelog**: [v0.19.0...v0.19.1](https://github.com/Dengda98/PyGRT/compare/v0.19.0...v0.19.1)

## PyGRT v0.19.0

This release reorganizes the **Python API** and introduces **surface-wave ambient noise simulation**. Existing Python scripts may need updates before use.

### Python API Changes

Functions previously accessed through `pygrt.utils` **are now organized by purpose** (Thanks to @seisman for his suggestion):

| Module | Purpose |
|--------|---------|
| `pygrt.io` | Read calculation results and fault files |
| `pygrt.plot` | Plot results and fault geometry |
| `pygrt.analytic` | Compute Lamb and Okada analytical solutions |
| `pygrt.tensor` | Process strain, stress, rotation, and Coulomb stress |
| `pygrt.coord` | Convert between local Cartesian and geographic coordinates |

**The old `pygrt.utils` interfaces are no longer available.** Update calls to use the corresponding modules above.

See the updated [Python API documentation](https://pygrt.readthedocs.io/zh-cn/latest/API/py_api.html) for function locations and usage.

### New Features and Improvements

- **Ambient noise simulation:** New `synnoise` CLI module and `PyModel1D.synnoise()` interface synthesize ZNE three-component ambient noise velocity records from Rayleigh and Love waves excited by random single-force sources, with parallel processing and reproducible random seeds.
- **New example:** An [ambient noise workflow](https://pygrt.readthedocs.io/zh-cn/latest/Gallery/ex25/ex25.html) demonstrates synthesis, segmentation, cross-correlation, and basic FTAN group- and phase-velocity picking.
- **SAC compatibility:** Aligned SAC header internal and unused variable names with ObsPy.
- **Installation:** Updated the installation documentation and removed ObsPy from runtime dependencies. Install ObsPy separately for examples that require it.

```bash
pip install --upgrade pygrt-kit
```

### Pull requests
* FIX: move obspy from runtime to documentation dependencies by [@Dengda98](https://github.com/Dengda98) in [#436](https://github.com/Dengda98/PyGRT/pull/436)
* DOC: rewrite installation page by [@Dengda98](https://github.com/Dengda98) in [#437](https://github.com/Dengda98/PyGRT/pull/437)
* REFAC: split Python `utils.py` into focused modules by [@Dengda98](https://github.com/Dengda98) in [#438](https://github.com/Dengda98/PyGRT/pull/438)
* FIX: tolerate floating-point rounding in sampled grid endpoints by [@Dengda98](https://github.com/Dengda98) in [#440](https://github.com/Dengda98/PyGRT/pull/440)
* FIX: align SAC header variable names with ObsPy by [@Dengda98](https://github.com/Dengda98) in [#441](https://github.com/Dengda98/PyGRT/pull/441)
* FEAT: add ambient noise synthesis with random single-force sources by [@Dengda98](https://github.com/Dengda98) in [#442](https://github.com/Dengda98/PyGRT/pull/442)
* DOC: add ambient noise simulation gallery example (ex25) by [@Dengda98](https://github.com/Dengda98) in [#443](https://github.com/Dengda98/PyGRT/pull/443)
* DOC: add FTAN example for ambient noise dispersion picking by [@Dengda98](https://github.com/Dengda98) in [#444](https://github.com/Dengda98/PyGRT/pull/444)


**Full Changelog**: [v0.18.0...v0.19.0](https://github.com/Dengda98/PyGRT/compare/v0.18.0...v0.19.0)

## PyGRT v0.18.0

This release expands PyGRT’s **dynamic finite-fault modeling and Coulomb stress workflows**, with new fault preparation tools, improved Green’s function interpolation, and more practical tutorials and examples.

### Highlights

- **Dynamic finite-fault synthesis:** Use finite-fault sources with individual source time functions and rupture delays in both `syn` and the analytical `lamb` module. Supports arbitrary receiver points and finite receiver faults.
- **Dynamic Coulomb stress:** New `sproj` and `coulomb` modules turn dynamic stress tensors into normal, shear, and Coulomb stress histories on receiver fault planes.
- **Finite-fault preparation tools:** Convert USGS/WISP PARAM and FSP models with `faultconvert`, generate subfaults and rupture delays with `faultdiv`, and export regular fault grids to NetCDF with `fault2nc` for visualization.
- **Improved Green’s function libraries:** Dynamic synthesis now supports interpolation between library nodes, with P-arrival alignment to reduce waveform smearing. FIM and SAFIM integration also include near-field terms.
- **Extended Lamb solutions and source time functions:** Isolate individual seismic phases, explore a moving vertical point force with `lamb1`, and use asymmetric cosine source time functions.

### New Examples and Tutorials

New [Gallery examples](https://pygrt.readthedocs.io/zh-cn/latest/Gallery/gallery.html) demonstrate:

- Lamb phase ray paths and individual waveforms.
- Dynamic displacement approaching the corresponding static solution.
- How finite-fault subdivision affects synthetic waveforms.
- Dynamic displacement and Coulomb stress from a USGS finite-fault model.
- P-arrival-aligned interpolation compared with ordinary interpolation and direct calculations.

A new tutorial uses **source animations to explain displacement versus velocity**, connecting source time histories with integration and differentiation settings. Dynamic waveform examples now emphasize step-source responses and show how different source time functions shape displacement waveforms.

Tutorials have also been reorganized, with downloadable example archives for easier reproduction. The static finite-fault example now uses the same USGS layered model as the dynamic example.

### Fixes and Compatibility

- Corrected convolution sample alignment and Lamb response handling when the output window begins after the response onset.
- Corrected the parabolic source time function to use a smooth, piecewise quadratic shape.
- Custom source time functions now support explicit time–amplitude samples with a different sampling interval, with automatic resampling and area normalization.
- Removed the NumPy `<2.0` dependency restriction.

### Upgrading

**Trapezoidal time-function parameters now specify rise, plateau, and fall durations**, rather than their ending times. The corrected parabolic function also changes results using `-Dp`.

Several CLI options have been standardized: tensor post-processing input uses `-G`, receiver faults use `-U`, and Lamb phase selection uses `-L`. Legacy Python stream-processing helpers and optional result-return behavior in file post-processing utilities have been removed.

Check the updated [documentation](https://pygrt.readthedocs.io/zh-cn/latest/) (Chinese) when adapting existing scripts.

```bash
pip install --upgrade pygrt-kit
```

### Pull requests
* FIX: correct Lamb sliding-wave phase naming and reciprocity mapping by [@Dengda98](https://github.com/Dengda98) in [#363](https://github.com/Dengda98/PyGRT/pull/363)
* FEAT: in lamb1, add moving vertical point-force solution by [@Dengda98](https://github.com/Dengda98) in [#364](https://github.com/Dengda98/PyGRT/pull/364)
* FEAT: add phase-selective Lamb solutions and Gallery example by [@Dengda98](https://github.com/Dengda98) in [#365](https://github.com/Dengda98/PyGRT/pull/365)
* FEAT: warn when unsupported modules read Q values by [@Dengda98](https://github.com/Dengda98) in [#366](https://github.com/Dengda98/PyGRT/pull/366)
* FIX: reject reserved model name "command" by [@Dengda98](https://github.com/Dengda98) in [#367](https://github.com/Dengda98/PyGRT/pull/367)
* REFAC: centralize model name in MODEL1D by [@Dengda98](https://github.com/Dengda98) in [#368](https://github.com/Dengda98/PyGRT/pull/368)
* REFAC: remove unexpected macro from lamb1 and stream output by [@Dengda98](https://github.com/Dengda98) in [#369](https://github.com/Dengda98/PyGRT/pull/369)
* REFAC: remove redundant "GRT" prefixes from struct names by [@Dengda98](https://github.com/Dengda98) in [#370](https://github.com/Dengda98/PyGRT/pull/370)
* REFAC: rename receiver-fault option and lamb-phase option by [@Dengda98](https://github.com/Dengda98) in [#371](https://github.com/Dengda98/PyGRT/pull/371)
* FIX: pass large distance lists through temporary files in Python by [@Dengda98](https://github.com/Dengda98) in [#372](https://github.com/Dengda98/PyGRT/pull/372)
* REFAC: move `rcv_points.[hc]` to `common/`, rename `static_output.[hc]` to `static_nc.[hc]` by [@Dengda98](https://github.com/Dengda98) in [#373](https://github.com/Dengda98/PyGRT/pull/373)
* REFAC: remove redundant cleanup before GRTRaiseError by [@Dengda98](https://github.com/Dengda98) in [#374](https://github.com/Dengda98/PyGRT/pull/374)
* REFAC: centralize indirect SAC header access and move rcvfn parameters to `resp` fields by [@Dengda98](https://github.com/Dengda98) in [#375](https://github.com/Dengda98/PyGRT/pull/375)
* REFAC: rewrite time function generation and unify discrete normalization by [@Dengda98](https://github.com/Dengda98) in [#376](https://github.com/Dengda98/PyGRT/pull/376)
* REFAC: remove redundant `isfinite` checks by [@Dengda98](https://github.com/Dengda98) in [#377](https://github.com/Dengda98/PyGRT/pull/377)
* REFAC: use `real_t` for waveform and signal processing by [@Dengda98](https://github.com/Dengda98) in [#378](https://github.com/Dengda98/PyGRT/pull/378)
* REFAC: unify static NetCDF receiver layouts and I/O by [@Dengda98](https://github.com/Dengda98) in [#379](https://github.com/Dengda98/PyGRT/pull/379)
* REFAC: rename file "rcv_points.[hc]" to "rcv_point.[hc]" by [@Dengda98](https://github.com/Dengda98) in [#380](https://github.com/Dengda98/PyGRT/pull/380)
* REFAC: use -G for dynamic tensor input directories by [@Dengda98](https://github.com/Dengda98) in [#381](https://github.com/Dengda98/PyGRT/pull/381)
* REFAC: simplify source naming, Python file APIs and validation by [@Dengda98](https://github.com/Dengda98) in [#382](https://github.com/Dengda98/PyGRT/pull/382)
* REFAC: share fault-plane stress projection and tighten Coulomb validation by [@Dengda98](https://github.com/Dengda98) in [#383](https://github.com/Dengda98/PyGRT/pull/383)
* FIX: unify zero-padded circular convolution and sample alignment by [@Dengda98](https://github.com/Dengda98) in [#384](https://github.com/Dengda98/PyGRT/pull/384)
* REFAC: centralize Green-function waveform output and SAC timing by [@Dengda98](https://github.com/Dengda98) in [#385](https://github.com/Dengda98/PyGRT/pull/385)
* FIX: prepare Lamb phase masks and preserve responses before output windows by [@Dengda98](https://github.com/Dengda98) in [#386](https://github.com/Dengda98/PyGRT/pull/386)
* FIX: enforce finite-source ZNE output and expose static synthesis threads by [@Dengda98](https://github.com/Dengda98) in [#387](https://github.com/Dengda98/PyGRT/pull/387)
* FEAT: add asymmetric cosine time function and redefine trapezoidal durations by [@Dengda98](https://github.com/Dengda98) in [#389](https://github.com/Dengda98/PyGRT/pull/389)
* REFAC: move coordinate conversion modules to `tools` and share core functions by [@Dengda98](https://github.com/Dengda98) in [#390](https://github.com/Dengda98/PyGRT/pull/390)
* REFAC: migrate package metadata to `pyproject.toml` by [@Dengda98](https://github.com/Dengda98) in [#391](https://github.com/Dengda98/PyGRT/pull/391)
* REFAC: pass depth arrays through temporary files and tidy module documentation by [@Dengda98](https://github.com/Dengda98) in [#394](https://github.com/Dengda98/PyGRT/pull/394)
* REFAC: unify fault source and receiver structures across static synthesis by [@Dengda98](https://github.com/Dengda98) in [#395](https://github.com/Dengda98/PyGRT/pull/395)
* FEAT: support finite-fault dynamic synthesis and GFs library interpolation by [@Dengda98](https://github.com/Dengda98) in [#397](https://github.com/Dengda98/PyGRT/pull/397)
* FEAT: support finite-fault sources and receiver geometries in Lamb synthesis by [@Dengda98](https://github.com/Dengda98) in [#398](https://github.com/Dengda98/PyGRT/pull/398)
* FEAT: add dynamic stress projection and Coulomb stress postprocessing by [@Dengda98](https://github.com/Dengda98) in [#399](https://github.com/Dengda98/PyGRT/pull/399)
* DOC: add gallery ex21, comparing dynamic and static displacements by [@Dengda98](https://github.com/Dengda98) in [#402](https://github.com/Dengda98/PyGRT/pull/402)
* REFAC: simplify module invocation tests by [@Dengda98](https://github.com/Dengda98) in [#401](https://github.com/Dengda98/PyGRT/pull/401)
* REFAC: remove legacy Python stream processing utilities by [@Dengda98](https://github.com/Dengda98) in [#403](https://github.com/Dengda98/PyGRT/pull/403)
* FIX: unify half-space model option for `okada` and `lamb` by [@Dengda98](https://github.com/Dengda98) in [#404](https://github.com/Dengda98/PyGRT/pull/404)
* FIX: support custom time functions with different sampling intervals by [@Dengda98](https://github.com/Dengda98) in [#405](https://github.com/Dengda98/PyGRT/pull/405)
* DOC: fix explicit receiver fault subdivision in static tutorial by [@Dengda98](https://github.com/Dengda98) in [#406](https://github.com/Dengda98/PyGRT/pull/406)
* FEAT: support disabling finite-fault subdivision by [@Dengda98](https://github.com/Dengda98) in [#408](https://github.com/Dengda98/PyGRT/pull/408)
* FIX: treat the first Coulomb fault column as a placeholder by [@Dengda98](https://github.com/Dengda98) in [#409](https://github.com/Dengda98/PyGRT/pull/409)
* REFAC: normalize finite-fault source terms and mechanisms by [@Dengda98](https://github.com/Dengda98) in [#410](https://github.com/Dengda98/PyGRT/pull/410)
* DOC: centralize simplified-Coulomb finite-fault format documentation by [@Dengda98](https://github.com/Dengda98) in [#411](https://github.com/Dengda98/PyGRT/pull/411)
* REFAC: share file identity checks and simplify option parsing by [@Dengda98](https://github.com/Dengda98) in [#412](https://github.com/Dengda98/PyGRT/pull/412)
* FEAT: add `faultdiv` and `fault2nc` modules by [@Dengda98](https://github.com/Dengda98) in [#413](https://github.com/Dengda98/PyGRT/pull/413)
* CI: use CentOS vault repositories and skip `yum makecache` by [@Dengda98](https://github.com/Dengda98) in [#414](https://github.com/Dengda98/PyGRT/pull/414)
* DOC: standardize finite-fault format naming as sCoulomb by [@Dengda98](https://github.com/Dengda98) in [#415](https://github.com/Dengda98/PyGRT/pull/415)
* DOC: add finite-fault subdivision gallery example by [@Dengda98](https://github.com/Dengda98) in [#416](https://github.com/Dengda98/PyGRT/pull/416)
* FEAT: use -G for static tensor input files by [@Dengda98](https://github.com/Dengda98) in [#417](https://github.com/Dengda98/PyGRT/pull/417)
* DOC: reorganize finite-fault tutorials and add Coulomb stress examples by [@Dengda98](https://github.com/Dengda98) in [#419](https://github.com/Dengda98/PyGRT/pull/419)
* FEAT: include near-field terms in FIM and SAFIM by [@Dengda98](https://github.com/Dengda98) in [#420](https://github.com/Dengda98/PyGRT/pull/420)
* DOC: reorganize tutorial examples and add downloadable archives by [@Dengda98](https://github.com/Dengda98) in [#421](https://github.com/Dengda98/PyGRT/pull/421)
* FIX: restore SAFIM sampling criteria while retaining near-field integrals by [@Dengda98](https://github.com/Dengda98) in [#422](https://github.com/Dengda98/PyGRT/pull/422)
* FEAT: add fault-plane metadata and rename `fault2nc` grid dimensions by [@Dengda98](https://github.com/Dengda98) in [#423](https://github.com/Dengda98/PyGRT/pull/423)
* FEAT: add USGS finite-fault conversion and dynamic Coulomb stress example by [@Dengda98](https://github.com/Dengda98) in [#424](https://github.com/Dengda98/PyGRT/pull/424)
* DOC: standardize module references and wording by [@Dengda98](https://github.com/Dengda98) in [#425](https://github.com/Dengda98/PyGRT/pull/425)
* FEAT: align P arrivals before dynamic Green-function interpolation by [@Dengda98](https://github.com/Dengda98) in [#426](https://github.com/Dengda98/PyGRT/pull/426)
* DOC: add gallery ex24, dynamic Green-function interpolation comparison example by [@Dengda98](https://github.com/Dengda98) in [#427](https://github.com/Dengda98/PyGRT/pull/427)
* FIX: remove NumPy 2 version restriction by [@Dengda98](https://github.com/Dengda98) in [#428](https://github.com/Dengda98/PyGRT/pull/428)
* DOC: use USGS layered model for static finite-fault example (gallery ex19) by [@Dengda98](https://github.com/Dengda98) in [#429](https://github.com/Dengda98/PyGRT/pull/429)
* DOC: explain displacement and velocity with source animations by [@Dengda98](https://github.com/Dengda98) in [#430](https://github.com/Dengda98/PyGRT/pull/430)
* FIX: use piecewise parabolic source time function by [@Dengda98](https://github.com/Dengda98) in [#431](https://github.com/Dengda98/PyGRT/pull/431)
* DOC: use step responses in dynamic waveform examples by [@Dengda98](https://github.com/Dengda98) in [#432](https://github.com/Dengda98/PyGRT/pull/432)
* DOC: add linked book covers to Lamb problem and introduction by [@Dengda98](https://github.com/Dengda98) in [#433](https://github.com/Dengda98/PyGRT/pull/433)


**Full Changelog**: [v0.17.2...v0.18.0](https://github.com/Dengda98/PyGRT/compare/v0.17.2...v0.18.0)

## PyGRT v0.17.2

This is primarily a **bug-fix release**. 

+ It fixes the incorrect `dt` factor in time-function convolution during dynamic synthesis and corrects coordinate transformations in Lamb derivative workflows. 
+ This release also introduces the new `lamb` module, which combines `lamb1`, `lamb2`, and `lamb3` to compute analytical dynamic full-wave solutions in a homogeneous half-space. Its SAC output follows the conventions of the `syn` module and includes the arrival times and names of relevant seismic phases. See the [Lamb problem documentation and example](https://pygrt.readthedocs.io/zh-cn/latest/Lamb_problem/lamb.html) for details.


**Full Changelog**: [v0.17.1...v0.17.2](https://github.com/Dengda98/PyGRT/compare/v0.17.1...v0.17.2)

## PyGRT v0.17.1

+ Improve Lamb-problem calculations and derivative workflows.
+ Support second-order mixed derivatives in Lamb's problem (`lamb2/3 -S`)
+ Add a new module, support computing receiver functions (`rcvfn`)

See [online documentation](https://pygrt.readthedocs.io/zh-cn/) for details, and run the command below to update.

```bash
pip install --upgrade pygrt-kit
```


### Pull requests
* REFAC: support complex horizontal wavenumbers by [@Dengda98](https://github.com/Dengda98) in [#341](https://github.com/Dengda98/PyGRT/pull/341)
* FEAT: add C module `rftn` for receiver-function calculation  by [@Dengda98](https://github.com/Dengda98) in [#342](https://github.com/Dengda98/PyGRT/pull/342)
* FEAT: add Python receiver-function wrapper by [@Dengda98](https://github.com/Dengda98) in [#344](https://github.com/Dengda98/PyGRT/pull/344)
* DOC: document receiver-function workflows and formulas by [@Dengda98](https://github.com/Dengda98) in [#345](https://github.com/Dengda98/PyGRT/pull/345)
* DOC: fix gallery section heading rendering by [@Dengda98](https://github.com/Dengda98) in [#346](https://github.com/Dengda98/PyGRT/pull/346)
* REFAC: standardize receiver identifiers as "rcv" by [@Dengda98](https://github.com/Dengda98) in [#347](https://github.com/Dengda98/PyGRT/pull/347)
* REFAC: rename receiver-function module to "rcvfn" by [@Dengda98](https://github.com/Dengda98) in [#348](https://github.com/Dengda98/PyGRT/pull/348)
* REFAC: centralize checked memory allocation macros by [@Dengda98](https://github.com/Dengda98) in [#349](https://github.com/Dengda98/PyGRT/pull/349)
* REFAC: centralize Lamb polynomial coefficient construction by [@Dengda98](https://github.com/Dengda98) in [#350](https://github.com/Dengda98/PyGRT/pull/350)
* FEAT: expose mixed spatial derivatives in Lamb APIs by [@Dengda98](https://github.com/Dengda98) in [#351](https://github.com/Dengda98/PyGRT/pull/351)
* DOC: document mixed Lamb derivative workflows by [@Dengda98](https://github.com/Dengda98) in [#353](https://github.com/Dengda98/PyGRT/pull/353)


**Full Changelog**: [v0.17.0...v0.17.1](https://github.com/Dengda98/PyGRT/compare/v0.17.0...v0.17.1)

## PyGRT v0.17.0

This is a **major update** since v0.16.1—we are one step closer to the **v1.0.0** stable release. It expands PyGRT from wave-number Green's-function workflows into a more integrated toolkit for **multi-depth libraries**, **finite-fault synthesis**, **static stress / Coulomb analysis**, **Okada solutions**, and **surface-wave modal analysis**—with a cleaner, CLI-aligned Python API throughout.

If you are upgrading from an earlier release, please skim the breaking changes below before updating scripts. The [online documentation](https://pygrt.readthedocs.io/zh-cn/) has been refreshed with new tutorials and examples for the features below.

```bash
pip install --upgrade pygrt-kit
```

---

### New Features

#### Multi-depth Green's function libraries & synthesis
- **Dynamic** and **static** Green's function libraries now support multiple source/receiver depths in one build.
- Synthesis supports **finite source faults** and **arbitrary receiver geometry** (including sCoulomb-format fault files).
- Static results can be output in **ZRT** or **ZNE** coordinates.
- See the [dynamic](https://pygrt.readthedocs.io/zh-cn/Tutorial/dynamic/dynlib.html) and [static](https://pygrt.readthedocs.io/zh-cn/Tutorial/static/stlib.html) library tutorials, and the [finite-fault examples](https://pygrt.readthedocs.io/zh-cn/Tutorial/static/src_fault.html).

#### Static stress, projection & Coulomb workflows
- New post-processing chain: `static_stress` → `static_sproj` → `static_coulomb`.
- Supports **finite receiver faults** and richer sCoulomb input formats.
- Walkthrough: [static solution tutorial](https://pygrt.readthedocs.io/zh-cn/Tutorial/static/index.html).

#### Okada solution
- New `okada` module (CLI: `grt okada`) for static displacement in a **uniform elastic half-space**, with point sources and sCoulomb-format finite faults, plus optional parallel processing.
- Background and examples: [Okada solution](https://pygrt.readthedocs.io/zh-cn/Okada_solution/okada.html).

#### Surface-wave Python API
- `PyModel1D.eigenv`, `PyModel1D.eigenfn`, and `PyModel1D.modsum` are now available in Python, matching the existing CLI modules.
- Tutorial: [surface-wave modal analysis](https://pygrt.readthedocs.io/zh-cn/Tutorial/modal/surface_wave.html).

#### Lamb problem extensions
- **`lamb2`**: generalized solution with Cartesian geometry and buried-receiver reciprocity.
- **`lamb3`**: generalized solution for buried source and receiver.
- Overview: [Lamb problem](https://pygrt.readthedocs.io/zh-cn/Lamb_problem/index.html).

#### Other additions
- Coordinate conversion helpers: `xy2geo` and `geo2xy`.
- `nthreads` exposed in Python wrappers for parallel runs.
- Improved DCM / k-integration behavior, zero-distance handling, and diagnostic forwarding from `grt` to Python.

---

### Breaking API Changes

> Old names are removed rather than silently aliased—calling them raises an error pointing to the new interface.

| Area | What changed |
|------|--------------|
| **`PyModel1D` paths** | Constructor now takes keyword-only `grn` / `stgrn` / `modelpath` instead of the old path arguments. Only pass the paths you actually need. |
| **Method names aligned with CLI** | e.g. `compute_grn` → `greenfn`, `compute_static_grn` → `static_greenfn`, `compute_syn` → `syn`, `compute_static_syn` → `static_syn`, `compute_travt1d` → `travt`. Same pattern for `strain`, `stress`, `rotation`, `okada`, `static_sproj`, `static_coulomb`, `lamb1`, … |
| **Synthesis APIs** | Redundant source-related arguments removed; source parameters are set at synthesis time in the intended way. |
| **Static grid coordinates** | Primary names are now `north` / `east` (with `xarr` / `yarr` kept for compatibility). |
| **NetCDF I/O** | `read_static_nc` replaced by generic readers: `read_nc`, `read_nc_variables`, and modal helpers such as `read_dispersion`, `read_eigenfunction`, … |
| **Modal NetCDF format** | 1-D model metadata is embedded in modal output files; dispersion data layout is flattened—update any custom readers accordingly. |
| **`lamb1` / `lamb2`** | `lamb1` is keyword-only with validated dimensionless time; `lamb2` uses the new Cartesian geometry interface. |

For module-level CLI options and Python signatures, see the [documentation home](https://pygrt.readthedocs.io/zh-cn/) and run `grt <module> -h`.

---
**Full Changelog**: [v0.16.1...v0.17.0](https://github.com/Dengda98/PyGRT/compare/v0.16.1...v0.17.0)


## PyGRT v0.16.1

Bug fixed, feature enhanced

### Pull requests
* FIX: use the epicenter distance of the GFs in the coordinate transformation of the static solution by [@Dengda98](https://github.com/Dengda98) in [#266](https://github.com/Dengda98/PyGRT/pull/266)
* Build(deps): Bump actions/checkout from 6 to 7 by @dependabot[bot] in [#267](https://github.com/Dengda98/PyGRT/pull/267)
* FEAT+FIX: support small epicentral distance, support adaptive upper bound, fix DCM for z-directive by [@Dengda98](https://github.com/Dengda98) in [#268](https://github.com/Dengda98/PyGRT/pull/268)


**Full Changelog**: [v0.16.0...v0.16.1](https://github.com/Dengda98/PyGRT/compare/v0.16.0...v0.16.1)

## PyGRT v0.16.0

Release _**Surface-wave modules**_ 

+ **eigenv**
+ **eigenfn**
+ **modsum**
+ **disp2asc**

See [documentation](https://pygrt.readthedocs.io/) for details.

### Pull requests
* REFAC: add a boolean array in struct GRT_MODEL1D to indicate whether each layer is a liquid layer by [@Dengda98](https://github.com/Dengda98) in [#227](https://github.com/Dengda98/PyGRT/pull/227)
* REFAC: split some kernel-related functions into P-SV and SH parts by [@Dengda98](https://github.com/Dengda98) in [#228](https://github.com/Dengda98/PyGRT/pull/228)
* REFAC: remove members `src_coefD(U)` from struct GRT_MODEL1D by [@Dengda98](https://github.com/Dengda98) in [#229](https://github.com/Dengda98/PyGRT/pull/229)
* REFAC: add member `srcrcv_isInserted` in struct GRT_MODEL1D by [@Dengda98](https://github.com/Dengda98) in [#231](https://github.com/Dengda98/PyGRT/pull/231)
* REFAC: for series of function "grt_get_layer_Dxx", use struct GRT_MODEL1D to pass the args by [@Dengda98](https://github.com/Dengda98) in [#232](https://github.com/Dengda98/PyGRT/pull/232)
* FIX: ModuleNotFoundError of 'pkg_resources' from obspy by [@Dengda98](https://github.com/Dengda98) in [#233](https://github.com/Dengda98/PyGRT/pull/233)
* DOC: rename an unique math label to avoid overlapping from that in other files by [@Dengda98](https://github.com/Dengda98) in [#235](https://github.com/Dengda98/PyGRT/pull/235)
* REFAC: just rename some temp vars for computing R/T matrix by [@Dengda98](https://github.com/Dengda98) in [#236](https://github.com/Dengda98/PyGRT/pull/236)
* FEAT: set boundary condition in module `kernel` by [@Dengda98](https://github.com/Dengda98) in [#237](https://github.com/Dengda98/PyGRT/pull/237)
* REFAC: split the model-related struct into two structs: MODEL1D and MODEL1D_STATE by [@Dengda98](https://github.com/Dengda98) in [#239](https://github.com/Dengda98/PyGRT/pull/239)
* REFAC: add argument `isElastic` in function `grt_update_mod1d_state_omega` by [@Dengda98](https://github.com/Dengda98) in [#240](https://github.com/Dengda98/PyGRT/pull/240)
* REFAC: reorganize and update "grt.h" by [@Dengda98](https://github.com/Dengda98) in [#241](https://github.com/Dengda98/PyGRT/pull/241)
* REFAC: add "grnspec.h/c" to handle the Green Functions spectra by [@Dengda98](https://github.com/Dengda98) in [#242](https://github.com/Dengda98/PyGRT/pull/242)
* DOC: update reference to  by [@Dengda98](https://github.com/Dengda98) in [#243](https://github.com/Dengda98/PyGRT/pull/243)
* FIX: cast numpy array type to 'NPCT_REAL_TYPE' explicitly by [@Dengda98](https://github.com/Dengda98) in [#244](https://github.com/Dengda98/PyGRT/pull/244)
* STYLE: update information in logo window by [@Dengda98](https://github.com/Dengda98) in [#245](https://github.com/Dengda98/PyGRT/pull/245)
* fix: sanitize subprocess call in gmtplot.py by @orbisai0security in [#246](https://github.com/Dengda98/PyGRT/pull/246)
* DOC: update citation by [@Dengda98](https://github.com/Dengda98) in [#247](https://github.com/Dengda98/PyGRT/pull/247)
* TEST: move the test data to another repo by [@Dengda98](https://github.com/Dengda98) in [#248](https://github.com/Dengda98/PyGRT/pull/248)
* FEAT: add modules for Surface-wave simulation by [@Dengda98](https://github.com/Dengda98) in [#249](https://github.com/Dengda98/PyGRT/pull/249)
* DOC: revise bibliography and citation style in document by [@Dengda98](https://github.com/Dengda98) in [#250](https://github.com/Dengda98/PyGRT/pull/250)
* DOC: add doi of Zhu et al., (2026) by [@Dengda98](https://github.com/Dengda98) in [#251](https://github.com/Dengda98/PyGRT/pull/251)
* FEAT: replace -Z and -O with -W in eigenfn by [@Dengda98](https://github.com/Dengda98) in [#252](https://github.com/Dengda98/PyGRT/pull/252)
* FEAT: rename eigv2asc to disp2asc, support -C for phase-vel dispersion and -U for group-vel dispersion by [@Dengda98](https://github.com/Dengda98) in [#253](https://github.com/Dengda98/PyGRT/pull/253)
* DOC: add manuals for several surface-wave modules by [@Dengda98](https://github.com/Dengda98) in [#254](https://github.com/Dengda98/PyGRT/pull/254)
* BUILD: avoid using formats like "-l:libXYZ.a" to link libraries in Mac by [@Dengda98](https://github.com/Dengda98) in [#255](https://github.com/Dengda98/PyGRT/pull/255)
* Build(deps): Bump actions/setup-python from 4 to 6 by @dependabot[bot] in [#258](https://github.com/Dengda98/PyGRT/pull/258)
* Build(deps): Bump softprops/action-gh-release from 1 to 3 by @dependabot[bot] in [#256](https://github.com/Dengda98/PyGRT/pull/256)
* Build(deps): Bump actions/checkout from 3 to 6 by @dependabot[bot] in [#260](https://github.com/Dengda98/PyGRT/pull/260)
* Build(deps): Bump actions/upload-artifact from 4 to 7 by @dependabot[bot] in [#259](https://github.com/Dengda98/PyGRT/pull/259)
* Build(deps): Bump actions/download-artifact from 4 to 8 by @dependabot[bot] in [#257](https://github.com/Dengda98/PyGRT/pull/257)
* DOC: rename "explain_-s.rst_" for case-insensitive system by [@Dengda98](https://github.com/Dengda98) in [#261](https://github.com/Dengda98/PyGRT/pull/261)
* DOC: update some example scripts for MACOS by [@Dengda98](https://github.com/Dengda98) in [#262](https://github.com/Dengda98/PyGRT/pull/262)
* DOC: add tutorials for surface-wave modules by [@Dengda98](https://github.com/Dengda98) in [#263](https://github.com/Dengda98/PyGRT/pull/263)
* DOC: update layout of gallery by [@Dengda98](https://github.com/Dengda98) in [#264](https://github.com/Dengda98/PyGRT/pull/264)
* DOC:  by [@Dengda98](https://github.com/Dengda98) in [#265](https://github.com/Dengda98/PyGRT/pull/265)

**Full Changelog**: [v0.15.0...v0.16.0](https://github.com/Dengda98/PyGRT/compare/v0.15.0...v0.16.0)

## PyGRT v0.15.0

- support Tension source
- support Free, Rigid and Halfspace boundary condition
- support skip amplitude compensation from imaginary frequency
- support set delay time related to the first P arrival
- avoid repetitive computation due to the same epicentral distances in static solution
- set the max frequency as the attenuation reference frequency
- support set new XY grid for static results
- update -R in module `(static_)greenfn` : **-R***r1/r2/dr*|*r1,r2,...*|*file*
- fix some typos and add some tests in documents
- fix some bugs

### Pull requests
* FEAT: support Tension source by [@Dengda98](https://github.com/Dengda98) in [#204](https://github.com/Dengda98/PyGRT/pull/204)
* TEST: tension source by [@Dengda98](https://github.com/Dengda98) in [#205](https://github.com/Dengda98/PyGRT/pull/205)
* DOC: tension source in module `(static_)syn` by [@Dengda98](https://github.com/Dengda98) in [#206](https://github.com/Dengda98/PyGRT/pull/206)
* TEST: add ex15, compare static soultion and 0-freq dynamic solution by [@Dengda98](https://github.com/Dengda98) in [#209](https://github.com/Dengda98/PyGRT/pull/209)
* FEAT: support Free, Rigid and Halfspace boundary condition by [@Dengda98](https://github.com/Dengda98) in [#212](https://github.com/Dengda98/PyGRT/pull/212)
* DOC: formula for Free, Rigid and Halfspace boundary condition by [@Dengda98](https://github.com/Dengda98) in [#213](https://github.com/Dengda98/PyGRT/pull/213)
* DOC: description and test for boundary condition by [@Dengda98](https://github.com/Dengda98) in [#214](https://github.com/Dengda98/PyGRT/pull/214)
* FIX: discard argument `allowLiquid` in function `PyModel1D.__init__()` by [@Dengda98](https://github.com/Dengda98) in [#218](https://github.com/Dengda98/PyGRT/pull/218)
* FEAT: support skip amplitude compensation from imaginary frequency by [@Dengda98](https://github.com/Dengda98) in [#219](https://github.com/Dengda98/PyGRT/pull/219)
* FEAT: support set delay time related to the first P arrival by [@Dengda98](https://github.com/Dengda98) in [#220](https://github.com/Dengda98/PyGRT/pull/220)
* FEAT: avoid repetitive computation due to the same epicentral distances in static solution by [@Dengda98](https://github.com/Dengda98) in [#221](https://github.com/Dengda98/PyGRT/pull/221)
* DOC: update Doxygen configuration to treat `.h` files as C language and set default domain by [@Dengda98](https://github.com/Dengda98) in [#223](https://github.com/Dengda98/PyGRT/pull/223)
* FEAT: set the max frequency as the attenuation reference frequency  by [@Dengda98](https://github.com/Dengda98) in [#224](https://github.com/Dengda98/PyGRT/pull/224)
* FEAT: support set new XY grid for static results by [@Dengda98](https://github.com/Dengda98) in [#225](https://github.com/Dengda98/PyGRT/pull/225)
* FEAT: update -R in module `(static_)greenfn` by [@Dengda98](https://github.com/Dengda98) in [#226](https://github.com/Dengda98/PyGRT/pull/226)


**Full Changelog**: [v0.14.0...v0.15.0](https://github.com/Dengda98/PyGRT/compare/v0.14.0...v0.15.0)

## PyGRT v0.14.0

+ add new module `kernel`
+ support "Direct Convergence Method" proposed by Zhu et al. (2026)
+ a more clearer way to select integration method and convergence method, see document about `-L` and `-C` in `greenfn` module
+ rearrange documents and add gallery
+ fix column name from `ker2asc` module
+ save z-derivative kernels when set `-e` or `calc_upar=True`

### Pull requests
* REFAC: add struct `K_INTEG` by [@Dengda98](https://github.com/Dengda98) in [#170](https://github.com/Dengda98/PyGRT/pull/170)
* DOC: a consistent way to run all scripts for document building by [@Dengda98](https://github.com/Dengda98) in [#171](https://github.com/Dengda98/PyGRT/pull/171)
* FEAT: add module `kernel` by [@Dengda98](https://github.com/Dengda98) in [#172](https://github.com/Dengda98/PyGRT/pull/172)
* DOC: update document for new module `kernel` by [@Dengda98](https://github.com/Dengda98) in [#173](https://github.com/Dengda98/PyGRT/pull/173)
* DOC: add extension "sphinx_last_updated_by_git" by [@Dengda98](https://github.com/Dengda98) in [#174](https://github.com/Dengda98/PyGRT/pull/174)
* REFAC: move some functions from `util.c` to `grt_greenfn.c` as static functions by [@Dengda98](https://github.com/Dengda98) in [#176](https://github.com/Dengda98/PyGRT/pull/176)
* DOC: remove ":updated_date:" in each .rst files by [@Dengda98](https://github.com/Dengda98) in [#177](https://github.com/Dengda98/PyGRT/pull/177)
* DOC: global last-updated date for homepage by [@Dengda98](https://github.com/Dengda98) in [#175](https://github.com/Dengda98/PyGRT/pull/175)
* FIX: initialize instead of copy K_INTEG in fim.c and safim.c by [@Dengda98](https://github.com/Dengda98) in [#178](https://github.com/Dengda98/PyGRT/pull/178)
* FEAT: a more convenient way to choose k-integral method by [@Dengda98](https://github.com/Dengda98) in [#179](https://github.com/Dengda98/PyGRT/pull/179)
* FEAT: save z-derivative kernels when set `-e` or `calc_upar=True` by [@Dengda98](https://github.com/Dengda98) in [#180](https://github.com/Dengda98/PyGRT/pull/180)
* DOC: rearrange "Advanced" documents by [@Dengda98](https://github.com/Dengda98) in [#183](https://github.com/Dengda98/PyGRT/pull/183)
* FIX: in ker2asc, wrong column names of PTAM's statsfile by [@Dengda98](https://github.com/Dengda98) in [#186](https://github.com/Dengda98/PyGRT/pull/186)
* FEAT: support Direct Convergence Method by [@Dengda98](https://github.com/Dengda98) in [#185](https://github.com/Dengda98/PyGRT/pull/185)
* DOC: clean outputs of scripts and fix some typos by [@Dengda98](https://github.com/Dengda98) in [#187](https://github.com/Dengda98/PyGRT/pull/187)
* FIX: keep receiver upward when source and receiver are at the same depth by [@Dengda98](https://github.com/Dengda98) in [#188](https://github.com/Dengda98/PyGRT/pull/188)
* DOC: update document to clarify the options for the convergence method and provide relevant explanations by [@Dengda98](https://github.com/Dengda98) in [#189](https://github.com/Dengda98/PyGRT/pull/189)
* DOC: add DCM document by [@Dengda98](https://github.com/Dengda98) in [#191](https://github.com/Dengda98/PyGRT/pull/191)
* DOC: build Gallery by [@Dengda98](https://github.com/Dengda98) in [#192](https://github.com/Dengda98/PyGRT/pull/192)
* DOC: add k_integ chart by [@Dengda98](https://github.com/Dengda98) in [#193](https://github.com/Dengda98/PyGRT/pull/193)
* REFAC: rearrange SACIO in `greenfn` and `syn` by [@Dengda98](https://github.com/Dengda98) in [#195](https://github.com/Dengda98/PyGRT/pull/195)
* REFAC: some macros about error checking by [@Dengda98](https://github.com/Dengda98) in [#197](https://github.com/Dengda98/PyGRT/pull/197)
* DOC: show version in the title of ducument homepage by [@Dengda98](https://github.com/Dengda98) in [#198](https://github.com/Dengda98/PyGRT/pull/198)
* REFAC: use English in Python functions document by [@Dengda98](https://github.com/Dengda98) in [#199](https://github.com/Dengda98/PyGRT/pull/199)
* DOC: update citation and reference link by [@Dengda98](https://github.com/Dengda98) in [#200](https://github.com/Dengda98/PyGRT/pull/200)
* TEST: add shallow source test for DCM and PTAM by [@Dengda98](https://github.com/Dengda98) in [#201](https://github.com/Dengda98/PyGRT/pull/201)
* DOC: display SVG-format figures by [@Dengda98](https://github.com/Dengda98) in [#202](https://github.com/Dengda98/PyGRT/pull/202)


**Full Changelog**: [v0.13.0...v0.14.0](https://github.com/Dengda98/PyGRT/compare/v0.13.0...v0.14.0)


## PyGRT v0.13.0

I've made **lots of enhancements (e.g. refactoring codes)** for future. 

For users' perspective, following mainly improvements were made:

+ discard usage `-S-1` in `greenfn` module, simplify `-S` can represent all indexes. Same as Python.
+ add `lamb1` module for solving the first-kind Lamb's problem using Feng and Zhang's solution, and add a [brief document](https://pygrt.readthedocs.io/zh-cn/latest/Lamb_problem/index.html) to show how to use it.
+ supplement the formulas in document, see [new formula](https://pygrt.readthedocs.io/zh-cn/latest/Formula/DS_zero.html).
+ add an automatic scheme to avoid waveform drifting, see [new document](https://pygrt.readthedocs.io/zh-cn/latest/Advanced/waveform_drift/waveform_drift.html).

### Pull requests
* FIX: import  __version__ by [@Dengda98](https://github.com/Dengda98) in [#120](https://github.com/Dengda98/PyGRT/pull/120)
* DOC: Fix typo (custom time function option) `-D0/file` by [@Dengda98](https://github.com/Dengda98) in [#121](https://github.com/Dengda98/PyGRT/pull/121)
* DOC: update help message of `lamb1` module by [@Dengda98](https://github.com/Dengda98) in [#123](https://github.com/Dengda98/PyGRT/pull/123)
* TEST: create `/test`, specifically for the testing in Github Actions by [@Dengda98](https://github.com/Dengda98) in [#122](https://github.com/Dengda98/PyGRT/pull/122)
* CI: simplify test_project by [@Dengda98](https://github.com/Dengda98) in [#124](https://github.com/Dengda98/PyGRT/pull/124)
* TEST: avoid ZeroError in static test by [@Dengda98](https://github.com/Dengda98) in [#125](https://github.com/Dengda98/PyGRT/pull/125)
* REFAC: use struct `RT_MATRIX` to manage the R/T coefficent matrices, and simplify function arguments by [@Dengda98](https://github.com/Dengda98) in [#127](https://github.com/Dengda98/PyGRT/pull/127)
* REFAC: add argument `k` in function `grt_mod1d_xa_xb`, and remove extra `omega` in functions about dwm, fim, safim and ptam by [@Dengda98](https://github.com/Dengda98) in [#128](https://github.com/Dengda98/PyGRT/pull/128)
* REFAC: remove function argument `stats`, move it to the struct by [@Dengda98](https://github.com/Dengda98) in [#129](https://github.com/Dengda98/PyGRT/pull/129)
* REFAC: rename type, use `real_t` and `cplx_t` by [@Dengda98](https://github.com/Dengda98) in [#131](https://github.com/Dengda98/PyGRT/pull/131)
* REFAC: remove type `MYINT`, use `int` and `size_t` by [@Dengda98](https://github.com/Dengda98) in [#132](https://github.com/Dengda98/PyGRT/pull/132)
* REFAC: replace remained `double` with `real_t` by [@Dengda98](https://github.com/Dengda98) in [#133](https://github.com/Dengda98/PyGRT/pull/133)
* FIX: in greenfn, update usage `-S-1` to `-S` by [@Dengda98](https://github.com/Dengda98) in [#134](https://github.com/Dengda98/PyGRT/pull/134)
* FIX: integer type conversion between `int` and `size_t` by [@Dengda98](https://github.com/Dengda98) in [#135](https://github.com/Dengda98/PyGRT/pull/135)
* FEAT: in `lamb1`, add two functions to solve two-type Rayleigh equations by [@Dengda98](https://github.com/Dengda98) in [#136](https://github.com/Dengda98/PyGRT/pull/136)
* BUILD: multi-threads building via `make -j4` by [@Dengda98](https://github.com/Dengda98) in [#137](https://github.com/Dengda98/PyGRT/pull/137)
* REFAC: create a kernel template for dynamic and static kernel by [@Dengda98](https://github.com/Dengda98) in [#139](https://github.com/Dengda98/PyGRT/pull/139)
* DOC: ——DS0 by [@Dengda98](https://github.com/Dengda98) in [#141](https://github.com/Dengda98/PyGRT/pull/141)
* FEAT: adjust function `grt_cmat2x2_inv`, move argument `stats` to the returned value by [@Dengda98](https://github.com/Dengda98) in [#144](https://github.com/Dengda98/PyGRT/pull/144)
* REFAC: assemble source coefficients functions of P-SV and SH by [@Dengda98](https://github.com/Dengda98) in [#140](https://github.com/Dengda98/PyGRT/pull/140)
* REFAC: move Generalized R/T matrix to struct `GRT_MODEL1D` by [@Dengda98](https://github.com/Dengda98) in [#146](https://github.com/Dengda98/PyGRT/pull/146)
* TEST: add ocean-earth model test by [@Dengda98](https://github.com/Dengda98) in [#143](https://github.com/Dengda98/PyGRT/pull/143)
* REFAC: optimize memory initialization by replacing the loop-based zeroing with `memset` by [@Dengda98](https://github.com/Dengda98) in [#148](https://github.com/Dengda98/PyGRT/pull/148)
* REFAC: add GCC_ALWAYS_INLINE qualifier to inline functions by [@Dengda98](https://github.com/Dengda98) in [#149](https://github.com/Dengda98/PyGRT/pull/149)
* REFAC: avoid repeated `_divdc` in grt_RT_matrix_ss_PSV by [@Dengda98](https://github.com/Dengda98) in [#150](https://github.com/Dengda98/PyGRT/pull/150)
* DOC: add an intro and simplify the homepage by [@Dengda98](https://github.com/Dengda98) in [#152](https://github.com/Dengda98/PyGRT/pull/152)
* DOC: new style for displaying the author and date by [@Dengda98](https://github.com/Dengda98) in [#153](https://github.com/Dengda98/PyGRT/pull/153)
* FEAT: add function `grt_delay_GRT_matrix` to avoid repeated recursion in dynamic case by [@Dengda98](https://github.com/Dengda98) in [#151](https://github.com/Dengda98/PyGRT/pull/151)
* REFAC: adjust the file locations of the "travt" module by [@Dengda98](https://github.com/Dengda98) in [#154](https://github.com/Dengda98/PyGRT/pull/154)
* REFAC: rearrange kernel template by [@Dengda98](https://github.com/Dengda98) in [#155](https://github.com/Dengda98/PyGRT/pull/155)
* FEAT: split the original kernel function into functions `GRT_matrix` and `GRT_build_QWV` by [@Dengda98](https://github.com/Dengda98) in [#156](https://github.com/Dengda98/PyGRT/pull/156)
* REFAC: remove obsolete macros in kernel definition by [@Dengda98](https://github.com/Dengda98) in [#157](https://github.com/Dengda98/PyGRT/pull/157)
* FIX: skip the complex frequency points with lower amplitudes by [@Dengda98](https://github.com/Dengda98) in [#158](https://github.com/Dengda98/PyGRT/pull/158)
* FIX: MILROW model thickness by [@Dengda98](https://github.com/Dengda98) in [#159](https://github.com/Dengda98/PyGRT/pull/159)
* DOC: set more suitable parameters for f-v spectra visualization by [@Dengda98](https://github.com/Dengda98) in [#160](https://github.com/Dengda98/PyGRT/pull/160)
* FIX: re-initiate R/T in every layer and add delay outside the macro "if" by [@Dengda98](https://github.com/Dengda98) in [#161](https://github.com/Dengda98/PyGRT/pull/161)
* DOC: “” by [@Dengda98](https://github.com/Dengda98) in [#162](https://github.com/Dengda98/PyGRT/pull/162)
* REFAC: define the data type of the QWV-related arrays by [@Dengda98](https://github.com/Dengda98) in [#164](https://github.com/Dengda98/PyGRT/pull/164)
* REFAC: define the data type of the INTEG-related arrays by [@Dengda98](https://github.com/Dengda98) in [#165](https://github.com/Dengda98/PyGRT/pull/165)
* REFAC: rename data type `QWVgrid` and `INTEGgrid` by [@Dengda98](https://github.com/Dengda98) in [#166](https://github.com/Dengda98/PyGRT/pull/166)
* REFAC:  remove macro `GRT_QWV_NUM`, and some adjustments to the related date types. by [@Dengda98](https://github.com/Dengda98) in [#168](https://github.com/Dengda98/PyGRT/pull/168)
* REFAC: use macro to manage static loop of ChnlGrid and IntegGrid by [@Dengda98](https://github.com/Dengda98) in [#169](https://github.com/Dengda98/PyGRT/pull/169)


**Full Changelog**: [v0.12.0...v0.13.0](https://github.com/Dengda98/PyGRT/compare/v0.12.0...v0.13.0)


## PyGRT v0.12.0

+ Support inpute distance file, like `grt greenfn -R<file> ...`
+ Add the exact closed-form solution the first-kind Lamb problem.
+ Fix some typos in comments of test shell scripts.
+ Update documents, fix some typos.

### Pull requests
* CI: use macos-15 for intel and arm64 arch by [@Dengda98](https://github.com/Dengda98) in [#111](https://github.com/Dengda98/PyGRT/pull/111)
* FEAT: support input distance file by [@Dengda98](https://github.com/Dengda98) in [#112](https://github.com/Dengda98/PyGRT/pull/112)
* add citation in README.md by [@Dengda98](https://github.com/Dengda98) in [#116](https://github.com/Dengda98/PyGRT/pull/116)
* FEAT: exact closed-form solution for the Lamb problem of the first kind by [@Dengda98](https://github.com/Dengda98) in [#117](https://github.com/Dengda98/PyGRT/pull/117)
* FEAT: update lamb1 interfaces by [@Dengda98](https://github.com/Dengda98) in [#118](https://github.com/Dengda98/PyGRT/pull/118)
* DOC: add lamb1 (the first-kind Lamb problem) by [@Dengda98](https://github.com/Dengda98) in [#119](https://github.com/Dengda98/PyGRT/pull/119)


**Full Changelog**: [v0.11.0...v0.12.0](https://github.com/Dengda98/PyGRT/compare/v0.11.0...v0.12.0)


## PyGRT v0.11.0

In this version, I have made **lots of enhancements** for future developments. From the user's perspective, mainly including:
+ support 4-column model (ignore Qp and Qs).
+ save static results in [NetCDF](https://www.unidata.ucar.edu/software/netcdf) format.
+ remove argument `prefix` to simplify the I/O of `syn`, `strain`, `stress` and `rotation`.
+ update usage of `-L` and `-K`.
+ add modules manual in Chinese.
+ rearrange the core code of R/T matrix.

### Pull requests
* STYLE: add macro `GRT_SAFE_FREE_PTR(_ARRAY)` to safely free allocated memory by [@Dengda98](https://github.com/Dengda98) in [#63](https://github.com/Dengda98/PyGRT/pull/63)
* FEAT: support 4-column model and use layer depth by [@Dengda98](https://github.com/Dengda98) in [#64](https://github.com/Dengda98/PyGRT/pull/64)
* REFAC: split R/T functions into P-SV and SH by [@Dengda98](https://github.com/Dengda98) in [#65](https://github.com/Dengda98/PyGRT/pull/65)
* DOC: fix some description typo in formula by [@Dengda98](https://github.com/Dengda98) in [#66](https://github.com/Dengda98/PyGRT/pull/66)
* REFAC: Split source coefs into P-SV and SH by [@Dengda98](https://github.com/Dengda98) in [#67](https://github.com/Dengda98/PyGRT/pull/67)
* FEAT: replace `sprintf` to `asprintf`, and define a macro by [@Dengda98](https://github.com/Dengda98) in [#68](https://github.com/Dengda98/PyGRT/pull/68)
* REFAC: use struct and wrapped functions to organize FFTW behaviors by [@Dengda98](https://github.com/Dengda98) in [#69](https://github.com/Dengda98/PyGRT/pull/69)
* FEAT: support upsampling factor in `greenfn -N` by [@Dengda98](https://github.com/Dengda98) in [#70](https://github.com/Dengda98/PyGRT/pull/70)
* FEAT: support upsampling factor in `greenfn -N` (part 2) by [@Dengda98](https://github.com/Dengda98) in [#71](https://github.com/Dengda98/PyGRT/pull/71)
* FIX: remove redundant process for last frequency point by [@Dengda98](https://github.com/Dengda98) in [#73](https://github.com/Dengda98/PyGRT/pull/73)
* DOC: z by [@Dengda98](https://github.com/Dengda98) in [#75](https://github.com/Dengda98/PyGRT/pull/75)
* REFAC: move headers to directory `include/grt/` and rename all public functions with prefix `grt` by [@Dengda98](https://github.com/Dengda98) in [#78](https://github.com/Dengda98/PyGRT/pull/78)
* FEAT: remove struct `PYMODEL1D`, use struct `GRT_MODEL1D` globally by [@Dengda98](https://github.com/Dengda98) in [#79](https://github.com/Dengda98/PyGRT/pull/79)
* REFAC: rename macros and global variables with prefix `GRT` by [@Dengda98](https://github.com/Dengda98) in [#80](https://github.com/Dengda98/PyGRT/pull/80)
* REFAC: use macro for comment head '#', and add related helper function by [@Dengda98](https://github.com/Dengda98) in [#81](https://github.com/Dengda98/PyGRT/pull/81)
* FEAT: rearange functions in `search.h/c` and `matrix.h`, with X macros by [@Dengda98](https://github.com/Dengda98) in [#82](https://github.com/Dengda98/PyGRT/pull/82)
* REFAC: use macro `GRTRaiseError` by [@Dengda98](https://github.com/Dengda98) in [#83](https://github.com/Dengda98/PyGRT/pull/83)
* FEAT: use `c` instead of `k` in definition of vertical wavenumber `a` and `b` by [@Dengda98](https://github.com/Dengda98) in [#84](https://github.com/Dengda98/PyGRT/pull/84)
* DOC: add static R/T formula by [@Dengda98](https://github.com/Dengda98) in [#85](https://github.com/Dengda98/PyGRT/pull/85)
* DOC: add SH wave R/T static formula by [@Dengda98](https://github.com/Dengda98) in [#86](https://github.com/Dengda98/PyGRT/pull/86)
* DOC: fix static source coefficients by [@Dengda98](https://github.com/Dengda98) in [#87](https://github.com/Dengda98/PyGRT/pull/87)
* FEAT: split delay matrix into a function by [@Dengda98](https://github.com/Dengda98) in [#88](https://github.com/Dengda98/PyGRT/pull/88)
* FIX: fillup the elastic params before returning the reading model function by [@Dengda98](https://github.com/Dengda98) in [#89](https://github.com/Dengda98/PyGRT/pull/89)
* FEAT: split delay matrix into a function (static) by [@Dengda98](https://github.com/Dengda98) in [#90](https://github.com/Dengda98/PyGRT/pull/90)
* REFAC: rename some functions for better development by [@Dengda98](https://github.com/Dengda98) in [#92](https://github.com/Dengda98/PyGRT/pull/92)
* STYLE: rename `b2a` and `k2a`, and move their `.c` files to `src/tools/` directory by [@Dengda98](https://github.com/Dengda98) in [#93](https://github.com/Dengda98/PyGRT/pull/93)
* REFAC: update usage of `zeta` in `greenfn` by [@Dengda98](https://github.com/Dengda98) in [#94](https://github.com/Dengda98/PyGRT/pull/94)
* FEAT: check unsorted layer depths by [@Dengda98](https://github.com/Dengda98) in [#95](https://github.com/Dengda98/PyGRT/pull/95)
* FEAT: update usage of -K, -L, -G, remove -V by [@Dengda98](https://github.com/Dengda98) in [#97](https://github.com/Dengda98/PyGRT/pull/97)
* FEAT: save static results in NetCDF format by [@Dengda98](https://github.com/Dengda98) in [#98](https://github.com/Dengda98/PyGRT/pull/98)
* DOC: support 4-column model by [@Dengda98](https://github.com/Dengda98) in [#99](https://github.com/Dengda98/PyGRT/pull/99)
* DOC: use term "pre-built" by [@Dengda98](https://github.com/Dengda98) in [#100](https://github.com/Dengda98/PyGRT/pull/100)
* DOC: rearrange Tutorial toctree by [@Dengda98](https://github.com/Dengda98) in [#101](https://github.com/Dengda98/PyGRT/pull/101)
* DOC: update English documents by [@Dengda98](https://github.com/Dengda98) in [#102](https://github.com/Dengda98/PyGRT/pull/102)
* FEAT: remove `-P<prefix>`, and simplify the input argument of `strain`, `stress` and `rotation` by [@Dengda98](https://github.com/Dengda98) in [#103](https://github.com/Dengda98/PyGRT/pull/103)
* FEAT: remove `-P<prefix>` (Part 2, static case) by [@Dengda98](https://github.com/Dengda98) in [#104](https://github.com/Dengda98/PyGRT/pull/104)
* DOC: add modules manual by [@Dengda98](https://github.com/Dengda98) in [#105](https://github.com/Dengda98/PyGRT/pull/105)
* DOC: update reference to module by [@Dengda98](https://github.com/Dengda98) in [#106](https://github.com/Dengda98/PyGRT/pull/106)
* DOC: add annotation about narrow `nt*dt` by [@Dengda98](https://github.com/Dengda98) in [#107](https://github.com/Dengda98/PyGRT/pull/107)


**Full Changelog**: [v0.10.0...v0.11.0](https://github.com/Dengda98/PyGRT/compare/v0.10.0...v0.11.0)


## PyGRT v0.10.0

This is a **major update** before releasing a _stable version_, primarily concerning the execution style of the C program (the Python interface remains unaffected). Recognizing that compiling multiple executables would **significantly hinder future maintenance and feature expansion**, and considering the current early-stage program isn't too complex yet, I decided to implement this change promptly. 

Inspired by  [`Git`](https://git-scm.com/) and [`GMT`](https://www.generic-mapping-tools.org/) programs, **PyGRT** will now compile into just one executable — **`grt`** — starting with this version. Similar to GMT, it will invoke different modules to perform various computational functions, for example:

``` bash
## Calculate Green's functions (equivalent to the old 'grt' command)
grt greenfn [arg1] [arg2] ...
## Synthesize theoretical seismograms (equivalent to the old 'grt.syn' command)
grt syn [arg1] [arg2] ...
## Calculate static Green's functions (equivalent to the old 'stgrt' command)
grt static greenfn [arg1] [arg2] ...
...
```

**`grt`** and each module's help documentation can be printed using `-h`. The [online documentation](https://pygrt.readthedocs.io/) has been updated accordingly, and all example scripts have been modified to reflect these changes.


### Pull requests
* DOC: update installation and remove some unused `*.po` files by [@Dengda98](https://github.com/Dengda98) in [#52](https://github.com/Dengda98/PyGRT/pull/52)
* FIX: allow zero Q^-1, and relevant attenuation scale equals 1.0 by [@Dengda98](https://github.com/Dengda98) in [#53](https://github.com/Dengda98/PyGRT/pull/53)
* Run C-command `grt` like GMT-style by [@Dengda98](https://github.com/Dengda98) in [#55](https://github.com/Dengda98/PyGRT/pull/55)
* FEAT: add grt -v to show the version by [@Dengda98](https://github.com/Dengda98) in [#56](https://github.com/Dengda98/PyGRT/pull/56)
* FIX: update new command in `example/` scripts by [@Dengda98](https://github.com/Dengda98) in [#57](https://github.com/Dengda98/PyGRT/pull/57)
* CI: add CFLAGS="-fPIC" in fftw builds in centos 7 docker by [@Dengda98](https://github.com/Dengda98) in [#58](https://github.com/Dengda98/PyGRT/pull/58)
* STYLE: alyways display `static_<name>` by [@Dengda98](https://github.com/Dengda98) in [#60](https://github.com/Dengda98/PyGRT/pull/60)
* DOC: add changelog.md by [@Dengda98](https://github.com/Dengda98) in [#61](https://github.com/Dengda98/PyGRT/pull/61)
* DOC: change switch color by [@Dengda98](https://github.com/Dengda98) in [#62](https://github.com/Dengda98/PyGRT/pull/62)
* FIX: update new command in `docs/` scripts, and update their description in doc by [@Dengda98](https://github.com/Dengda98) in [#59](https://github.com/Dengda98/PyGRT/pull/59)


**Full Changelog**: [v0.9.2...v0.10.0](https://github.com/Dengda98/PyGRT/compare/v0.9.2...v0.10.0)


##   PyGRT v0.9.2

In Github Actions, use CentOS 7 docker to compile PyGRT, to support `glibc` >= 2.17 (ensure compatibility as much as possible).

### Pull requests
* REFAC: some tiny change for downward compatibility by [@Dengda98](https://github.com/Dengda98) in [#50]([#50](https://github.com/Dengda98/PyGRT/pull/50))
* Bump to PyGRT v0.9.2 by [@Dengda98](https://github.com/Dengda98) in [#51](https://github.com/Dengda98/PyGRT/pull/51)


**Full Changelog**: [v0.9.1...v0.9.2](https://github.com/Dengda98/PyGRT/compare/v0.9.1...v0.9.2)


##   PyGRT v0.9.1

Bugfix release addressing issues in **v0.9.0**'s source located in liquid. Update recommended: `pip install --upgrade pygrt-kit`

### Pull requests
* DOC: add note about near-field in FIM and SAFIM by [@Dengda98](https://github.com/Dengda98) in [#46](https://github.com/Dengda98/PyGRT/pull/46)
* FEAT: update colorstr by [@Dengda98](https://github.com/Dengda98) in [#47](https://github.com/Dengda98/PyGRT/pull/47)
* FIX: add some warning about source in liquid by [@Dengda98](https://github.com/Dengda98) in [#48](https://github.com/Dengda98/PyGRT/pull/48)
* Bump to PyGRT v0.9.1 by [@Dengda98](https://github.com/Dengda98) in [#49](https://github.com/Dengda98/PyGRT/pull/49)


**Full Changelog**: [v0.9.0...v0.9.1](https://github.com/Dengda98/PyGRT/compare/v0.9.0...v0.9.1)


##  PyGRT v0.9.0

I'm very excited to announce the new release of **PyGRT v0.9.0** has supported for computing synthetic seismograms with **liquid layers**, with results validated against CPS330's `rspec96` module for accuracy. The [documentation](https://pygrt.readthedocs.io/zh-cn/dev/Formula/index.html) has been updated to include the corresponding formulas. This release is particularly useful for studies involving ocean. 

Upgrade via `pip install --upgrade pygrt-kit`.



### Pull requests
*  by [@Dengda98](https://github.com/Dengda98) in [#29](https://github.com/Dengda98/PyGRT/pull/29)
* BUILD: fix makefile by [@Dengda98](https://github.com/Dengda98) in [#30](https://github.com/Dengda98/PyGRT/pull/30)
* REFAC: update temp var for `R_EVL` to improve code readability by [@Dengda98](https://github.com/Dengda98) in [#31](https://github.com/Dengda98/PyGRT/pull/31)
* DOC: add RT.rst and RT_formula.ipynb by [@Dengda98](https://github.com/Dengda98) in [#33](https://github.com/Dengda98/PyGRT/pull/33)
* Support liquid layer by [@Dengda98](https://github.com/Dengda98) in [#34](https://github.com/Dengda98/PyGRT/pull/34)
* add document about R/T matrix formula by [@Dengda98](https://github.com/Dengda98) in [#35](https://github.com/Dengda98/PyGRT/pull/35)
* TEST: add compare_results_liquid example by [@Dengda98](https://github.com/Dengda98) in [#36](https://github.com/Dengda98/PyGRT/pull/36)
* FIX: use nonzero minimum Vb in python by [@Dengda98](https://github.com/Dengda98) in [#37](https://github.com/Dengda98/PyGRT/pull/37)
* allow zero vs for computing sythetic seismogram and stress  by [@Dengda98](https://github.com/Dengda98) in [#38](https://github.com/Dengda98/PyGRT/pull/38)
* FIX: raise error if receiver located on the interface where liquid exist by [@Dengda98](https://github.com/Dengda98) in [#39](https://github.com/Dengda98/PyGRT/pull/39)
* TEST: add seafloor example by [@Dengda98](https://github.com/Dengda98) in [#40](https://github.com/Dengda98/PyGRT/pull/40)
* DOC: add a note to support liquid layer by [@Dengda98](https://github.com/Dengda98) in [#41](https://github.com/Dengda98/PyGRT/pull/41)
* REFAC: remove unused code by [@Dengda98](https://github.com/Dengda98) in [#42](https://github.com/Dengda98/PyGRT/pull/42)
* DOC: add description about liquid layer supporting by [@Dengda98](https://github.com/Dengda98) in [#43](https://github.com/Dengda98/PyGRT/pull/43)
* Bump to PyGRT v0.9.0 by [@Dengda98](https://github.com/Dengda98) in [#44](https://github.com/Dengda98/PyGRT/pull/44)
* CI: add some tests by [@Dengda98](https://github.com/Dengda98) in [#45](https://github.com/Dengda98/PyGRT/pull/45)


**Full Changelog**: [v0.8.0...v0.9.0](https://github.com/Dengda98/PyGRT/compare/v0.8.0...v0.9.0)


##  PyGRT v0.8.0

I'm excited to announce that **now PyGRT supports Self-Adaptive Filon's Integration Method(SAFIM)**, a powerful tool to efficiently compute Green's Functions at large epicentral distances.

![image](https://pygrt.readthedocs.io/zh-cn/v0.8.0/_images/safim.png)

### Pull requests
* Refactor codes, and support Self-Adaptive Filon's Integration Method (SAFIM) by [@Dengda98](https://github.com/Dengda98) in [#27](https://github.com/Dengda98/PyGRT/pull/27)
* DOC: add SAFIM by [@Dengda98](https://github.com/Dengda98) in [#28](https://github.com/Dengda98/PyGRT/pull/28)


**Full Changelog**: [v0.7.0...v0.8.0](https://github.com/Dengda98/PyGRT/compare/v0.7.0...v0.8.0)


##  PyGRT v0.7.0


### Pull requests
* add English docs by [@Dengda98](https://github.com/Dengda98) in [#24](https://github.com/Dengda98/PyGRT/pull/24)
* REMOVE: remove `iwk0` parameter by [@Dengda98](https://github.com/Dengda98) in [#25](https://github.com/Dengda98/PyGRT/pull/25)
* update FIM (code and doc), add warning about `dk` in FIM by [@Dengda98](https://github.com/Dengda98) in [#26](https://github.com/Dengda98/PyGRT/pull/26)


**Full Changelog**: [v0.6.0...v0.7.0](https://github.com/Dengda98/PyGRT/compare/v0.6.0...v0.7.0)


##  PyGRT v0.6.0

### Pull requests
* DOC: add "strain and stress calculation" in Tutorial, and fix some typos by [@Dengda98](https://github.com/Dengda98) in [#16](https://github.com/Dengda98/PyGRT/pull/16)
* Update stats file (kernel functions value in integration ) format, python reading functions, add `grt.k2a` command by [@Dengda98](https://github.com/Dengda98) [#17](https://github.com/Dengda98/PyGRT/pull/17)
* DOC: add `integ_converg` in Toturial by [@Dengda98](https://github.com/Dengda98) [#18](https://github.com/Dengda98/PyGRT/pull/18)
* FEAT: add dist in output of function `pygrt.utils.read_statsfile_ptam` by [@Dengda98](https://github.com/Dengda98) [#19](https://github.com/Dengda98/PyGRT/pull/19)
* DOC: Refactor tutorial scripts and documentation for clarity and consistency by [@Dengda98](https://github.com/Dengda98) [#20](https://github.com/Dengda98/PyGRT/pull/20)
* DOC: add `grt.travt` in Tutorial by [@Dengda98](https://github.com/Dengda98) [#21](https://github.com/Dengda98/PyGRT/pull/21)
* add `read_kernels_freqs()` function, add "kernel frequency response" in Tutorial by [@Dengda98](https://github.com/Dengda98) [#22](https://github.com/Dengda98/PyGRT/pull/22)
* Support rotation tensor calculation in both dynamic and static case by [@Dengda98](https://github.com/Dengda98) [#23](https://github.com/Dengda98/PyGRT/pull/23)

**Full Changelog**: [v0.5.1...v0.6.0](https://github.com/Dengda98/PyGRT/compare/v0.5.1...v0.6.0)

![view_stats](https://github.com/Dengda98/PyGRT/raw/main/example/view_integ_stats/view_stats.png)
![imag_G](https://github.com/Dengda98/PyGRT/raw/main/example/kernel_freq_response/imag_G.png)


##  PyGRT v0.5.1

+ **Now both Python and C can compute displacement, strain and stress in dynamic and static cases.**
+ **Fix some math error and text error**, such as, unit mixing (`km` and `cm`) in spatial derivatives in Python, coordinate of moment tensor is NED (North, East, Downward)  , ...
+ **Chinese document is available**, see [here](https://pygrt.readthedocs.io/zh-cn/). Thanks @xichaoqiang for revision.


### Pull requests
* Support static displacements, strain and stress calculations in Python by [@Dengda98](https://github.com/Dengda98) in [#14](https://github.com/Dengda98/PyGRT/pull/14)
* Build online docs, and upload to ReadtheDocs by [@Dengda98](https://github.com/Dengda98) in [#15](https://github.com/Dengda98/PyGRT/pull/15)
> `docs/` folder has been removed from the following `*.tar.gz`

**Full Changelog**: [v0.4.0...v0.5.1](https://github.com/Dengda98/PyGRT/compare/v0.4.0...v0.5.1)



## PyGRT v0.4.0

Now in C-level, **PyGRT** can compute **displacements, strain and stress in both dynamic and static case.** Python-level will follow up in later minor version.

### Pull requests
* Rearrange directory of C source files by [@Dengda98](https://github.com/Dengda98) in [#6](https://github.com/Dengda98/PyGRT/pull/6)
* FIX: segfault when call `write_stats` in `ptam.c` by [@Dengda98](https://github.com/Dengda98) in [#7](https://github.com/Dengda98/PyGRT/pull/7)
* FEAT: support spatial derivatives of displacements by [@Dengda98](https://github.com/Dengda98) in [#9](https://github.com/Dengda98/PyGRT/pull/9)
* add simple tool `grt.b2a` to convert waveforms data in SAC file into ASCII file. by [@Dengda98](https://github.com/Dengda98) in [#10](https://github.com/Dengda98/PyGRT/pull/10)
* Add some features and fix some bugs about source signals by [@Dengda98](https://github.com/Dengda98) in [#11](https://github.com/Dengda98/PyGRT/pull/11)
* Support stress and strain calculation by [@Dengda98](https://github.com/Dengda98) in [#12](https://github.com/Dengda98/PyGRT/pull/12)
* Big update: Support static displacements calculation, Support strain and stress calculation for dynamic and static case by [@Dengda98](https://github.com/Dengda98) in [#13](https://github.com/Dengda98/PyGRT/pull/13)


**Full Changelog**: [v0.2.0...v0.4.0](https://github.com/Dengda98/PyGRT/compare/v0.2.0...v0.4.0)


## PyGRT v0.2.0 

Support Linux, MacOS and Windows

- [x] Linux
- [x] MacOS 
- [x] **Windows**

### Pull requests
* Pre-compiled binary programs and Libraries on Linux, MacOS and **Windows**. You can simply run `pip install pygrt-kit` to install the new version.
  - Linux and MacOS. 
    Dynamic library of `OpenMP` is needed, while in general it has already been included in `GNU` compiler. So if program complain that "libgomp.so not found" or python said "you may need other dependency", just add one step to install `OpenMP`.
  - **Native Windows!!**  
    Different from Linux and MacOS, `OpenMP` are statically linked. You can just open a `cmd` (not `PowerShell`) or `Anaconda Prompt`, directly run the program.

* Improve compatibility, and fix some bugs by [@Dengda98](https://github.com/Dengda98) in [#4](https://github.com/Dengda98/PyGRT/pull/4)



**Full Changelog**: [v0.2.0](https://github.com/Dengda98/PyGRT/commits/v0.2.0)