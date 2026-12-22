## Using CREST subprojects

Newer versions of CREST use external projects. Pinned versions/commits below
reflect the current `subprojects/*.wrap` revisions (and matching git submodule
checkouts).

**Direct subprojects** (toggled via a CREST build option, all enabled by default):

| Library | Description | Build Option | Pinned version | git submodule | CMake build | `meson` build |
| ------- | ----------- | ------------ | ------------- | :-----------: | :---------: | :-----------: |
| [`tblite`](https://github.com/tblite/tblite) | A lightweight implementation of the GFN1 and GFN2-xTB Hamiltonians | `-DWITH_TBLITE=true` (default) | `v0.8.0` (`e14351b`) | ✅ | ✅ | ✅ |
| [`toml-f`](https://github.com/toml-f/toml-f) | A TOML parser for Fortran | `-DWITH_TOMLF=true` (default) | `v0.5.2` (`28f4601`) | ✅ | ✅ | ✅ |
| [`gfn0`](https://github.com/pprcht/gfn0) | A GFN0-xTB standalone library | `-DWITH_GFN0=true` (default) | `v0.1.1` (`d77fea8`) | ✅ | ✅ | ✅ |
| [`gfnff`](https://github.com/pprcht/gfnff) | A GFN-FF standalone library | `-DWITH_GFNFF=true` (default) | `v0.3.2` (`4e6131f`) | ✅ | ✅ | ✅ |
| [`libpvol`](https://github.com/pprcht/libpvol) | Molecular volume/surface library (PV, XHCFF) | `-DWITH_LIBPVOL=true` (default) | branch `build-update` (`010bdda`) | ✅ | ✅ | ✅ |
| [`lwoniom`](https://github.com/crest-lab/lwoniom) | A lightweight ONIOM implementation | `-DWITH_LWONIOM=true` (default) | `v0.0.2` (`9430975`) | ✅ | ✅ | ✅ |
| [`fmlip_relay`](https://github.com/pprcht/fmlip-relay) | Relay interface to the fmlip ML/IP potential | `-DWITH_FMLIP_RELAY=true` (default) | `v0.1.0` (`67eec12`) | ✅ | ✅ | ✅ |

**Transitive dependencies** (pulled in automatically by the above — mostly
through `tblite` — with no separate CREST build option):

| Library | Description | Pulled in via | Pinned version | git submodule | CMake build | `meson` build |
| ------- | ----------- | ------------- | ------------- | :-----------: | :---------: | :-----------: |
| [`mctc-lib`](https://github.com/grimme-lab/mctc-lib) | Modular computation tool chain library (I/O, data types) | `tblite` | `v0.7.0` (`aec7f40`) | ✅ | ✅ | ✅ |
| [`multicharge`](https://github.com/grimme-lab/multicharge) | Electronegativity-equilibration partial charges | `tblite` | `v0.6.0` (`576f499`) | ✅ | ✅ | ✅ |
| [`dftd4`](https://github.com/dftd4/dftd4) | DFT-D4 dispersion correction | `tblite` | `v4.3.1` (`1107ea7`) | ✅ | ✅ | ✅ |
| [`s-dftd3`](https://github.com/dftd3/simple-dftd3) | Simple DFT-D3 dispersion correction | `tblite` | `v1.7.0` (`84cb7cd`) | ✅ | ✅ | ✅ |
| [`ddx`](https://github.com/ddsolvation/ddX) | Domain-decomposition implicit solvation | `tblite` | `v1.0.0` (`23de728`) | ✅ | ✅ | ✅ |
| [`jonquil`](https://github.com/toml-f/jonquil) | JSON support for TOML Fortran | `mctc-lib` | `v0.3.1` (`297fb2c`) | ❌ (wrap-redirect) | ✅ | ✅ |
| [`mstore`](https://github.com/grimme-lab/mstore) | Molecular structure store (unit-test data) | `tblite` (tests) | `v0.4.0` (`6a16612`) | ✅ | ✅ | ✅ |
| [`test-drive`](https://github.com/fortran-lang/test-drive) | Lightweight unit-testing framework | tests | `v0.6.1` (`c506771`) | ✅ | ✅ | ✅ |

> Note: `libpvol` has no tagged releases yet, so it tracks a
> branch tip (commit shown). `jonquil` is not a CREST submodule — its version is
> whatever `mctc-lib` pins via a wrap-redirect.


Both `cmake` and `meson` should be **able to handle the download automatically** (with meson being a little bit better at this). The build option can be specified in the respective setup step.

The projects are also set up as `git` submodules (see table), pinned to the same versions.
To check them out by hand, in the CREST main directory use
```bash
git submodule update --init --recursive
```
and repeat this after every `git pull`, since the pinned versions change between CREST versions.

Do not use `git submodule update --remote`: it replaces the pinned versions by the newest commits of the remote branches, which may not build or may give different results.

Alternatively, a source directory of the respective project can be placed in the subprojects directory, or a symbolic link can be set.
