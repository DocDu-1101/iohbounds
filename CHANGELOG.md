# Changelog

All notable changes are listed here. The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/) and the project uses [semantic versioning](https://semver.org/).

## [Unreleased]

### Changed
- README and `CITATION.cff` now give the Zenodo DOI (10.5281/zenodo.25194832).
- The licence file is now `LICENSE.txt` (same MIT text), as SoftwareX asks for README.md and LICENSE.txt in the repository.

## [0.1.1] - 2026-12-14

No code changes. Released again so that the Zenodo GitHub integration archives the package and assigns a DOI (the integration was switched on after 0.1.0 was published).

## [0.1.0] - 2026-12-14

First release.

### Added
- Readings, cleaning (20-200 mmHg) and one value per time point (direct MAP preferred, then median).
- Computation rules: source (`case`, `time`, `max`), carry-forward limit, merging order, minute flooring, five-minute (or other) arterial window medians with phase.
- Exposure measures and three-way classification (flagged / not flagged / indeterminate).
- Minute grid.
- Simulation tools: synthetic MAP traces, fixed and random recording intervals, donor patterns.
- Tests on synthetic data only (hand-worked cases); validation script against the R reference implementation.
