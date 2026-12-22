# Reference-LAPACK SPD source closure

This directory contains an unmodified, minimal source closure from the
official Reference-LAPACK 3.12.1 release for these public entry points:

- `DPOTRF`: Cholesky factorization;
- `DPOTRS`: solve from a Cholesky factor;
- `DPOTRI`: inverse from a Cholesky factor.

The closure includes the reference BLAS routines reached by those entry
points. It intentionally does not claim to be a complete LAPACK or optimized
BLAS distribution. The Apsis wrapper performs validation, equilibration,
near-singularity policy, status handling, and atomic batching outside this
unmodified dependency.

## Reproducible source identity

- Version: `3.12.1`
- Release date: `2025-01-08`
- Official source:
  `https://www.netlib.org/lapack/lapack-3.12.1.tar.gz`
- Downloaded archive size: `8067105` bytes
- Downloaded archive SHA-256:
  `37B00C90947488521F475B5A187FFF4DA4A5CFE61B525EFCACF7A97F39A45EC6`
- License: modified BSD / SPDX `BSD-3-Clause`; the verbatim upstream text is
  in [`LICENSE`](LICENSE).
- Retrieval and verification date: `2026-08-11`

`SOURCE_MANIFEST.sha256` records the SHA-256 of every redistributed upstream
file. Source files were copied from `SRC/` and `BLAS/SRC/` in the archive
without edits or line-ending conversion. This local FPM package exists only
to compile that pinned closure consistently with the repository-pinned FPM
toolchain.

No system BLAS, Conda MKL runtime, or machine-specific import library is used
by this package. The reference implementation is deterministic and portable;
it is not presented as a threaded or high-performance BLAS.
