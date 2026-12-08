# Building RTTOV 13.1 with gfortran 13 and Python 3.12+

Three problems, three fixes. With them the core library builds in about 10 minutes
and 28 of the 32 forward-model tests in `rttov_test/test_fwd.sh` pass against the
reference output. The 4 that fail (AIRS, IASI) need HDF5 coefficient files, which
are not in the archive and are not needed here.

## 1. Compile stalls on `src/other/rttov_bpr_init.F90`

The file is only 114 lines, but it fills lookup tables with implied-do array
constructors, for example

    TACOS2 = ACOS( (/ (I, I=64000,99250) /) / 100000.0_JPRB )

gfortran's front end evaluates these as constant expressions at compile time.
Folding ACOS over arrays of up to 35,251 elements takes hours at any optimisation
level; it ran for more than 15 minutes here before being stopped. Replace the six
constructors (`CPHI`, `TACOS1`–`TACOS5`) with plain DO loops that give the same
values at run time:

    DO I = 64000, 99250
      TACOS2(LBOUND(TACOS2,1) + I - 64000) = ACOS(I / 100000.0_JPRB)
    ENDDO

The patched file is `rttov_bpr_init.F90` in this folder. Copy it over
`src/other/rttov_bpr_init.F90`; it then compiles in 0.1 s. This routine only sets up
the Baran ice-cloud phase function, so clear-sky infrared runs never use it.

Also build serially (`make` without `-j`). With `-j8` two jobs wrote the same module
file at the same moment and the build stopped.

## 2. Python wrapper: f2py now needs meson

numpy 2 on Python 3.12+ builds f2py extensions with meson. Install it first:

    pip install meson ninja

The wrapper Makefile passes relative include paths (`../.././/mod`). meson builds in
a temporary folder, where those paths do not exist, so run f2py by hand with
absolute paths:

    R=/path/to/rttov131
    cd $R/tmp-gfortran/wrapper && cp -f $R/src/wrapper/f2py_f2cmap .f2py_f2cmap
    FFLAGS="-fPIC -I$R/mod -I$R/include" f2py -c $R/src/wrapper/rttov_wrapper_f2py.F90 \
      -m rttov_wrapper_f2py -I$R/mod -I$R/include -L$R/lib \
      -lrttov13_wrapper -lrttov13_mw_scatt -lrttov13_emis_atlas -lrttov13_brdf_atlas \
      -lrttov13_other -lrttov13_parallel -lrttov13_coef_io -lrttov13_main
    cp rttov_wrapper_f2py*.so $R/lib/rttov_wrapper_f2py.so

## 3. pyrttov uses `collections.Iterable`

`collections.Iterable` was removed in Python 3.10. In `wrapper/pyrttov/__init__.py`,
change it to `collections.abc.Iterable` and add `import collections.abc`.

## Build commands

    cd rttov131/src
    ../build/Makefile.PL RTTOV_HDF=0 RTTOV_F2PY=1
    make ARCH=gfortran INSTALLDIR=./
