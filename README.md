tibercad
========

tiberCAD is a multiscale/multiphysics TCAD software, developed at the Electronic Engineering
Department of Tor Vergata University of Rome since 2005. Its main distinctive feature is the
combination of continuum models with atomistic ones in a single simulation environment.
The software is divided into a core and modules. The modules implement the actual physical models.
The code is heavily based on the [libMesh FEM library](https://libmesh.github.io), and uses [PETSc](https://www.mcs.anl.gov/petsc) and [SLEPc](http://slepc.upv.es/) numerical libraries.

See CONTRIBUTORS for a list of peope that contributed to tiberCAD.

License
-------

The tiberCAD core is distributed as is, under the conditions of the Lesser GNU General Public
License (LGPL) version 3.0.

Modules are released under the GNU General Public License (GPL) version 3.0, unless otherwise noted


Compilation
-----------

tiberCAD can be compiled by defining a site configuration in compilation/site_config.sh and running build_all. This will download necessary libraries and configure and compile all code. Example site configurations are in the site_configuration subdirectory.
For example, in a Debian 12 or compatible systems (like Ubuntu 24.04 or other derived distros), you might do

```bash
sudo apt install libopenmpi-dev cmake   #install some utility packages needed for the compilation 
cd compilation/
ln -s site_configuration/debian_12.sh site_config.sh
./build_all
```

This will download and compile PETSc, SLEPc, Boost libraries and libmesh.

CUDA builds and GPU selection
-----------------------------

CUDA toolkit detection remains part of TiberCAD configuration. An existing
CUDA-enabled installation needs no new configure option for KPM. After
updating the shared CUDA code, run the normal top-level `make` to update
both the core and its modules.

The common build defaults to `CUDA_ARCHS=auto`: it asks the configured
`nvcc` for all supported generic GPU targets, emits their native images
and includes PTX for the newest target. It does not inspect the GPU on the
build machine, so a CPU-only login node can build for GPU compute nodes.
This increases compilation time and binary size. For an intentionally
restricted deployment, `make CUDA_ARCHS="70 80"` selects specific numeric
targets; architecture options in `NVCCFLAGS` override automatic selection.
Targets must be supported by that toolkit. Hardware removed from a newer
toolkit needs a compatible older toolkit and dependency stack.

KPM and TiberCAD's uptight build wrapper use this same configuration.
Compiler/version/flag changes invalidate stale CUDA objects automatically.
The wrapper passes make variables to the independent uptight build; it
does not modify that library's sources or impose a TiberCAD dependency on it.
Build errors propagate instead of silently reusing an older library.

At runtime the common CUDA API respects `CUDA_VISIBLE_DEVICES`, including
scheduler GPU masks and UUIDs. Under SLURM, with a nonempty GPU mask and
no explicit `CUDA_DEVICE_ORDER`, startup sets `CUDA_DEVICE_ORDER=PCI_BUS_ID`
before `MPI_Init`. This matches SLURM/NVML numbering instead of CUDA's
default performance-based ordering. Explicit ordering is preserved and
`CUDA_VISIBLE_DEVICES` is never rewritten. GPU logs include both variables.
One visible GPU is selected directly;
otherwise node-local MPI rank selects an ordinal cyclically. This maps
ranks to devices; it does not turn a single-GPU algorithm into a multi-GPU
algorithm. KPM uses one GPU on its solver root. Normally users only request
a GPU from the scheduler and enable their module's GPU backend. They do
not need to export `CUDA_SELECT_GPU`. An explicit value remains supported
as an ordinal in the visible list, starting at zero; legacy scripts that
copy `CUDA_VISIBLE_DEVICES` into it are also accepted. GPU logs identify
the device actually selected.

For module authors, declare `CUDA_SOURCES`, use `CUDA_OBJECTS` in the
module's dependencies and include the normal `Make.rules`. Shared
`Make.cuda` supplies architecture policy, compile flags and configuration
stamps. Host-side code can include `tibercad/utils/CudaRuntime.h` and call
`CudaRuntime::select_device()`; the public interface needs no CUDA headers.
Embedded applications should call `CudaRuntime::prepare_environment()`
before initializing MPI or any CUDA-using library.
CPU-only builds retain the API and report an error only if GPU execution
is requested. External libraries with a legacy device selector can be
called through `CudaRuntime::LegacyDeviceScope`, which restores the
environment after the call. Library-specific kernels still need their
own compatibility checks; KPM checks its image before expensive work.

Tagging and releases
--------------------

The script tools/release.sh can be used to create release versions consistent with tags. Release tags are of the form v3.5.1, the script takes the version numer without the leading "v" as input.

Citation
--------

If you use TiberCAD for a publication, we kindly ask to cite the following papers

```bibtex
@article{2011multiscale,
  title={The multiscale paradigm in electronic device simulation},
  author={Auf der Maur, Matthias and Penazzi, Gabriele and Romano, Giuseppe and Sacconi, Fabio and Pecchia, Alessandro and Di Carlo, Aldo},
  journal={IEEE Trans. Electron Devices},
  volume={58},
  pages={1425},
  doi = {10.1109/TED.2011.2114666},
  year={2011}
}
```


```bibtex
@article{2008tibercad,
  title={TiberCAD: towards multiscale simulation of optoelectronic devices},
  author={Auf der Maur, Matthias and Povolotskyi, Michael and Sacconi, Fabio and Pecchia, Alessandro and Romano, Giuseppe and Penazzi, Gabriele and Di Carlo, Aldo},
  journal={Opt. Quantum Electron.},
  volume={40},
  doi={10.1007/s11082-009-9272-7},
  pages={1077},
  year={2008}
}

```





