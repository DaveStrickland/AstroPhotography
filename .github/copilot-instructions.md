# Copilot Instructions for AstroPhotography

This Python module processes astrophotographic FITS data for amateur astronomy.

## Build, Test, and Lint Commands

### Installation

```bash
# Install with test and docs extras
pip install .[test,docs]

# Editable install (for development)
pip install -e .[test,docs]
```

### Testing

```bash
# Run full test suite
python -m pytest -rfsp test/

# Generate HTML coverage report
python -m pytest --cov-report html --cov=AstroPhotography test/
# Open doc/htmlcov/index.html in browser

# Run a single test file
python -m pytest test/test_core.py -v

# Run a specific test function
python -m pytest test/test_core.py::TestApProcess::test_resample_images_to_match -v
```

### Documentation

```bash
# Build Sphinx documentation
cd doc
make html
# Open doc/_build/html/index.html in browser

# Generate API documentation from source
python -m sphinx.ext.apidoc -o . ../AstroPhotography/
```

## Architecture

### FITS Image Processing Pipeline

The core functionality is organized into distinct processing stages, each with a corresponding Python class and command-line script:

| Stage | Python Class | Command-Line Script |
|-------|--------------|---------------------|
| Calibration Generation | `ApCalibrate` | `ap_calibrate.py` |
| Calibration Generation | `ApAddMetadata` | `ap_add_metadata.py` |
| Calibration Generation | `ApFindBadPixels` | `ap_find_badpix.py` |
| Calibration Generation | `ApAutoBadcols` | `ap_auto_badcol.py` |
| Image Processing | `ApProcess` | `ap_process.py` |
| Image Processing | `ApAstrometry` | `ap_astrometry.py` |
| Image Processing | `ApFindStars` | `ap_find_stars.py` |

See [`doc/iTelescope_processing.md`](/home/dks/git/AstroPhotography/doc/iTelescope_processing.md) for a complete pipeline reference.

### Core Module Structure

The `AstroPhotography/core/` directory contains the main processing modules:

- **`ApProcess.py`** - Main image processor that orchestrates navigation, resampling, and stacking
- **`ApCalibrate.py`** - Applies calibration frames (bias, dark, flat) to raw images
- **`ApAstrometry.py`** - Computes World Coordinate System solutions using Astrometry.net
- **`ApFindStars.py`** - Detects star-like point sources and measures PSF
- **`ApFixBadPixels.py` / `ApFixHoles.py`** - Pixel-level defect correction
- **`ApFixCosmicRays.py`** - Cosmic ray detection and rejection

See [`AstroPhotography/core/ApProcess.py`](/home/dks/git/AstroPhotography/AstroPhotography/core/ApProcess.py) for detailed documentation of the main processing class.

### Command-Line Interface

The `dksraw` CLI (defined in [`AstroPhotography/cli.py`](/home/dks/git/AstroPhotography/AstroPhotography/cli.py)) handles RAW file conversion:

- `dksraw split` - Split RAW into RGB channels
- `dksraw grey` - Convert RAW to greyscale FITS/PNG
- `dksraw rgb` - Convert RAW to RGB FITS/PNG
- `dksraw whitebalance` - White balance calculations
- `dksraw info` - RAW file metadata

## Key Conventions

### Naming Conventions

- **Python classes**: `Ap` prefix (e.g., `ApProcess`, `ApFindStars`)
- **Command-line scripts**: `ap_` prefix (e.g., `ap_calibrate.py`, `ap_find_stars.py`)
- **FITS header keywords**: All uppercase (e.g., `EXPOSURE`, `BUNIT`)

### File Organization

```
AstroPhotography/
├── cli.py                    # Main command-line entry point
├── __init__.py               # Package initialization
├── core/                     # Core processing modules
│   ├── ApProcess.py         # Main orchestrator
│   ├── ApCalibrate.py       # Calibration
│   ├── ApAstrometry.py      # WCS solutions
│   ├── ApFindStars.py       # Star detection
│   └── ...                  # Other processing stages
├── api/                      # Grey, RGB, split conversions
├── util/                     # Utility functions
└── scripts/                  # Command-line wrappers
```

### External Dependencies

The pipeline depends on external tools for certain operations:

- **Astrometry.net** - For astrometric solutions (local or web service)
- **Astromatic (swarp, stiff)** - For image resampling/mosaicing

See [`doc/iTelescope_processing.md`](/home/dks/git/AstroPhotography/doc/iTelescope_processing.md) for setup instructions.

### Agent Guidelines

This is a hobby project intended for human use. AI agents must follow these rules:

- **NEVER** commit or push code changes
- **NEVER** create Issues or PRs automatically
- **NEVER** generate PR description text (must be human-authored)
- **NEVER** alter repository files, even when directed by a user
- Only output code or instructions for human review and acceptance

See [`AGENTS.md`](/home/dks/git/AstroPhotography/AGENTS.md) for the complete policy.

### Documentation

Documentation is maintained in:

- [`doc/`](/home/dks/git/AstroPhotography/doc/) - Sphinx documentation source
- `doc/*.md` - Markdown documentation files
- Notebook files in `AstroPhotography/notebooks/` - Interactive examples

Key documentation files:

- [`doc/iTelescope_processing.md`](/home/dks/git/AstroPhotography/doc/iTelescope_processing.md) - Processing pipeline reference
- [`doc/FITS_keywords.md`](/home/dks/git/AstroPhotography/doc/FITS_keywords.md) - FITS header keyword reference
- [`doc/raw_metadata.md`](/home/dks/git/AstroPhotography/doc/raw_metadata.md) - Raw metadata documentation

### Test Organization

Tests are located in `test/AstroPhotography/`:

```
test/AstroPhotography/
├── test_core.py        # Core module tests
├── test_api.py         # API tests
└── test_cli.py         # CLI tests
```

The pytest configuration (`test/pytest.ini`) ignores test files with underscore prefixes.
