# Third-Party Notices

Apsis is an independent Modern Fortran astrodynamics engine. It contains **no** legacy Fortran 77
code and has no affiliation with UT Austin CSR or UTOPIA.

## Bundled Third-Party Libraries

1. **IAU SOFA (`extern/sofa-fpm`)**
   - Copyright (C) 2023 IAU SOFA Board.
   - Licensed under the SOFA Software License (see headers inside `extern/sofa-fpm/src/sofa_20231011.f`).
   - This packaging is not an official IAU SOFA distribution.

2. **Reference LAPACK subset (`extern/lapack-reference-spd`)**
   - Copyright (c) 1992-2024 The University of Tennessee and The University of Tennessee Research Foundation.
   - Licensed under the Modified BSD License (`extern/lapack-reference-spd/LICENSE`).

3. **IERS Conventions Software Derived Modules**
   - Modules: `src/stations/apsis_ocean_tidal_loading.f90`, `src/stations/apsis_hardisp_tables.f90`, `src/stations/apsis_solid_earth_tide.f90`, `src/frames/apsis_tidal_eop.f90`, and `src/frames/apsis_subdaily_eop.f90`.
   - Copyright (C) 2008 IERS Conventions Center.
   - Derived works under the IERS Conventions Software License (`extern/iers-hardisp-v1.3.0/LICENSE.txt`); these modules are not software distributed by or endorsed by the IERS Conventions Center.

4. **NRLMSIS 2.1 (`src/dynamics/nrlmsis21_official`, local research/non-profit use only; excluded from MIT License and public release)**
   - This software incorporates the MSIS® empirical atmospheric model software designed and provided by NRL. Use is governed by the Open Source Academic Research License Agreement contained in the file `src/dynamics/nrlmsis21_official/nrlmsis2.1_license.txt`.
   - Any commercial use is prohibited without written consent from NRL; remove `src/dynamics/nrlmsis21_official` before public MIT or commercial redistribution.

## External Data Products (Not Bundled)

Ephemerides (JPL DE430/DE442, Moon PA DE440 PCK), gravity fields (EGM2008, GRGM1200A),
ocean tides (FES2014b), Earth orientation parameters (IERS finals2000A / C04), and leap seconds
are not redistributed in this repository. Download them directly from their official providers
(JPL/NAIF, ICGEM, IERS, AVISO) and pass `--data-root <dir>` at runtime.
