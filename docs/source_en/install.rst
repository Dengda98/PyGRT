Installation
============

.. |gr| replace:: `GitHub Releases <https://github.com/Dengda98/PyGRT/releases>`__

1. Choose an installation method
--------------------------------

**PyGRT** can be called from Python scripts or run in a terminal with the :command:`grt` command.
Both interfaces use the same executable. **The standalone command-line program does not require Python**.

+ Python, or both Python and the command line: see :ref:`install-python`
+ Command line only: see :ref:`install-cli`
+ Modifying C source code, or when no prebuilt version fits the current system: see :ref:`install-source`

Prebuilt versions support **Linux (x86_64), macOS (Intel and Apple Silicon), and Windows (x86_64)**.

.. _install-python:

2. Install the Python package
-----------------------------

1. We recommend installing PyGRT in an isolated environment, such as a
   `conda <https://anaconda.org>`_ environment.

   .. code-block:: bash

       pip install pygrt-kit

   Dependencies are installed automatically. The package is named **pygrt-kit** when installed and
   **pygrt** when imported in Python.

2. Check that it imports correctly:

   .. code-block:: bash

       python -c "import pygrt; print(pygrt.__version__)"

The Python interface requires no :envvar:`PATH` configuration.

2.1 Enable command-line access (optional)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

You do not need to download the package again. First, locate the installed executable.

.. code-block:: bash

    python -m pygrt.print

Add the directory corresponding to **PyGRT executable file directory** in the output to
:envvar:`PATH` as described in :ref:`Configure PATH <install-path>`, then run
:command:`grt -h` to verify it.

2.2 Install from a local package (optional)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

You may also download the prebuilt **.tar.gz** archive for your operating system and architecture from
|gr|. Extract it and run the following from its root directory:

.. code-block:: bash

    pip install .


.. _install-cli:

3. Install the standalone command-line program
----------------------------------------------

1. **Download and extract**

   Download the prebuilt **.tar.gz** archive for your operating system and architecture from |gr|,
   extract it, and retain the complete directory. The executable is located in
   :file:`pygrt/C_extension/bin/`.

2. **Configure PATH**

   .. _install-path:

   **Linux / macOS**: Replace the path below with the absolute path to the executable directory and
   run this in a terminal:

   .. code-block:: bash

       export PATH="/path/to/pygrt/C_extension/bin:$PATH"

   To make this permanent, add the line to your shell's configuration file (for example,
   :file:`~/.bashrc` for Bash or :file:`~/.zshrc` for Zsh), then reopen the terminal.

   **Windows**: In the Environment Variables settings, add the absolute path to the executable
   directory to the user variable **Path**, then reopen the terminal.

3. **Verify the installation**

   .. code-block:: bash

       grt -h
       grt greenfn -h

   The first command lists available modules; the second displays help for the
   :doc:`Module/greenfn` module. All modules use the following syntax; see :doc:`Module/index`
   for specific options:

   .. code-block:: text

       grt <module-name> [<module-options>]


.. _install-source:

4. Build from source
--------------------

Compile from source only when you need to modify the C source or cannot use a prebuilt version.

1. **Obtain the source**

   Download the source from the project repository:

   .. code-block:: bash

       git clone https://github.com/Dengda98/PyGRT.git
       cd PyGRT

2. **Install build dependencies**

   Install **GNU GCC** with OpenMP support, **make**, and the development libraries for |NetCDF|
   and |FFTW| (including headers). FFTW must provide both double- and single-precision versions,
   namely **fftw3** and **fftw3f**. If you compile these dependencies yourself, enable **-fPIC** so
   they can be used to build shared libraries.

3. **Compile the program**

   Run the following from the source root:

   .. code-block:: bash

       cd pygrt/C_extension
       make CC=gcc -j

   The :command:`gcc` shipped with macOS is not GNU GCC. Install GNU GCC separately and specify its
   actual name explicitly, for example :command:`make CC=gcc-16 -j`; the version number must match
   the compiler installed on your system.

4. **Install and verify**

   Finish the installation for your preferred interface.

   * **Command line**: add the generated :file:`bin/` directory to :envvar:`PATH` as described in
     :ref:`Configure PATH <install-path>`, then run :command:`grt -h`
   * **Python**: return to the source root, run :command:`pip install .`, then verify as described
     in :ref:`install-python`


5. Optional tools
-----------------

Some documentation examples use `ObsPy <https://docs.obspy.org/>`_ to read and plot SAC waveforms;
install ObsPy as instructed before reproducing those examples. If you prefer the `Seismic Analysis
Code (SAC) <http://www.iris.edu/ds/nodes/dmc/forms/sac/>`_ for processing output waveforms, you may
apply for a download. SAC is not required to run **PyGRT**.


6. Frequently asked questions
-----------------------------

**grt not found in the terminal**
    Check that the executable directory has been added to :envvar:`PATH`, then reopen the terminal.

**Python cannot find grt**
    Confirm that you installed the prebuilt package for the correct platform; when using the
    repository source, complete :ref:`install-source` first.

**Missing OpenMP runtime library (common on macOS)**
    Install GNU GCC and its OpenMP runtime library. If a specific library version is still missing,
    build from source on the local machine.

**Incompatible GLIBC version**
    :ref:`Build from source <install-source>` on the current system.

**Headers or libraries not found during compilation**
    Confirm that the FFTW and NetCDF development libraries are installed. Add the header directory
    to :envvar:`C_INCLUDE_PATH` and the library directory to :envvar:`LIBRARY_PATH`. For example,
    if dependencies are installed under :file:`/usr/local/`:

    .. code-block:: bash

        export C_INCLUDE_PATH="/usr/local/include${C_INCLUDE_PATH:+:$C_INCLUDE_PATH}"
        export LIBRARY_PATH="/usr/local/lib${LIBRARY_PATH:+:$LIBRARY_PATH}"

    Then rerun the compilation command.
