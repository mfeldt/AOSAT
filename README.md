<img src="/src/aosat/img/aosat_logo.png" width="350px"/>


Adaptive Optics Simulation Analysis Tool


Description
===========

Extensive analysis of sets of residual wavefront phasescreens as output by many adaptive optics simulation tools

Installation
============

Install the released package from PyPI:

```bash
python -m pip install aosat
```

The PyPI package includes the first ten phase screens from each simulation
example. The full datasets are available in the repository. Reports from the
smaller datasets will differ from those using all screens.

For a checkout of the repository:

```bash
python -m pip install .
```

For releases, run `python -m build` to build the wheel from the source
distribution. Upload only the newly built files; old files in `dist/` may
contain the full datasets.

Documentation
=============

Our shiny new and pretty extensive documentation is now over on readthedocs: https://aosat.readthedocs.io

Paper
=====

There is a publication in preparation which will be linked here once in print.

Note
====

This project has been set up using PyScaffold 3.1. For details and usage
information on PyScaffold see https://pyscaffold.org/.
