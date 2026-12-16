============
Installation
============

Installing via PyPI
===================

If you have an NVIDIA GPU and driver running and cuda installed, make sure to make use of cupy! A very good idea is to switch to the conda environment where you want to use aosat. If you don't have one yet, create one like so:

.. code::

  $ conda create --name aosat # Due to licensing issues, make sure to use miniforge instead of the regular conda. 

If not yet present in your environment, install cupy

.. code::

  $ conda install cupy


Next, install aosat with:

.. code::

  $ python -m pip install aosat


Installing development version
==============================

1. Make a new empty directory, e.g. like this:

.. code::

  $ mkdir AOSAT
  $ cd AOSAT


2. Clone the repository

.. code::

  $ git clone https://github.com/mfeldt/AOSAT.git


.. _virtualenv:

3. Create and activate a virtual environment (if you don't know/have virtualenv, use pip to install it)

.. code::

  $ virtualenv -p python3.6 venv
  $ source venv/bin/activate

(This assumes using bash, there's also venv/bin/activate.csh and a few others)

4. Change to the repository and install:

.. code::

 $ cd AOSAT
 $ python -m pip install .


That's it, python should install the package and all required dependencies!

Verifying the installation
==========================

While still verifying that the installation is fine, you can do the following:

1. run the test suite

.. code::

  $ python -m pip install '.[testing]'
  $ python -m pytest


2. Try the individual modules

.. code::

  $ python -m aosat.analyze

Ideally everything should terminate without failures. Beware it may take a while.

Optional GPU support
====================

AOSAT uses NumPy on the CPU by default. When CuPy is installed, AOSAT selects
CuPy for array operations and FFTs; this requires a compatible NVIDIA GPU.
CuPy is optional; install a version compatible with your CUDA environment
using the `CuPy installation instructions
<https://docs.cupy.dev/en/stable/install.html>`_.

The startup log states whether NumPy (CPU) or CuPy (GPU backend) is selected.
