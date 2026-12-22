0.3 (2026-12-10)
----------------

- Fixed the sign of the upper-limit likelihood (@tlasecamichelle).
- Upper limits now include the additional variance from `add_sigma`.
- Fixed the sigma prior, which was being counted twice.
- Fixed the filter weighting used for the band-averaged fluxes.
- Fixed the parameters used by `compare_models` when `add_sigma=True`.
- Applied burn-in to the final run, and fixed duplicate starting walkers.
- Added support for the latest versions of numpy and astropy.
- Corrected the references for the dust opacities.

0.2 (2025-12-03)
----------------

- Added documentation to specify redshift or distance.
- Added support for Spitzer (@AstronoMoore).
- Preparing for Zenodo submission.

0.1 (2025-07-14)
----------------

- Added support for three component models.
- Fixed bugs in the fitting routine.
- Added additional variance parameter.
- Improved readthedocs documentation.

0.0.2 (2025-06-03)
----------------

- Added support for optically thick dust.
- Fixed bug in the plotting limits.
- Improved readthedocs documentation.
- Added support for NIRCam.

0.0.1 (2025-05-08)
----------------

- First instance of `dustysn`.
