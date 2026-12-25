# Test Improvement Plan for AstroPhotography

## Overview

This document outlines a plan to improve unit test coverage for the `AstroPhotography` package, focusing on the `api`, `core`, and `util` modules. The plan excludes `__init__.py` files and focuses on implementing comprehensive pytest-based tests using existing library imports.

---

## Current State

### Existing Test Infrastructure

- **Test Framework**: pytest
- **Coverage Tool**: pytest-cov and coverage.py
- **Current Test Files**:
  - `test/AstroPhotography/test_core.py` - Tests for `RawConv` class
  - `test/AstroPhotography/test_api.py` - API module tests
  - `test/AstroPhotography/test_cli.py` - CLI tests
  - `test/AstroPhotography/core/test_config.py` - Configuration tests
  - `test/AstroPhotography/core/test_logger.py` - Logger tests
- **Test Data Directory**: `test/AstroPhotography/data/`

### Code Coverage Targets (to be confirmed)

- **Line Coverage**: 94%
- **Function Coverage**: 90%
- **Branch Coverage**: 85%

---

## Code to Test

### Files Requiring Unit Tests

#### Core Module (`AstroPhotography/core/`)

The following Python files need unit test coverage (18 files):

| File | Lines | Primary Functionality |
|------|-------|----------------------|
| `ApAddMetadata.py` | 573 | Metadata management for FITS files |
| `ApAstrometry.py` | 886 | World Coordinate System solutions |
| `ApAutoBadcols.py` | 832 | Automatic bad column detection |
| `ApCalibrate.py` | 514 | Calibration frame application |
| `ApFindBadPixels.py` | 540 | Bad pixel detection |
| `ApFindStars.py` | 1,471 | Star detection and PSF measurement |
| `ApFitsRasterizer.py` | 830 | FITS image rasterization |
| `ApFixBadPixels.py` | 546 | Bad pixel correction |
| `ApFixCosmicRays.py` | 502 | Cosmic ray detection and rejection |
| `ApFixHoles.py` | 1,038 | Hole detection and repair |
| `ApGradientToMask.py` | 290 | Gradient-based mask generation |
| `ApImArith.py` | 309 | Image arithmetic operations |
| `ApMasterCal.py` | 516 | Master calibration creation |
| `ApMeasureBackground.py` | 580 | Background measurement |
| `ApMeasureStars.py` | 1,287 | Star measurement and photometry |
| `ApProcess.py` | 3,865 | Main processing orchestrator |
| `ApQualitySummarizer.py` | 373 | Quality assessment |
| `config.py` | 127 | Configuration management |
| `logger.py` | 93 | Logging utilities |
| `RawConv.py` | 656 | RAW file conversion (partial coverage exists) |

**Total Lines**: 15,828 lines of code

#### API Module (`AstroPhotography/api/`)

The following Python files need unit test coverage (4 files):

| File | Lines | Primary Functionality |
|------|-------|----------------------|
| `grey.py` | 51 | Grey-scale image conversion |
| `rgb.py` | 47 | RGB image conversion |
| `split.py` | 45 | RAW to RGB channel splitting |

**Total Lines**: 143 lines of code

#### Utility Module (`AstroPhotography/util/`)

The following Python files need unit test coverage (7 files):

| File | Lines | Primary Functionality |
|------|-------|----------------------|
| `check.py` | 126 | Validation and checking utilities |
| `datautils.py` | 244 | Data processing utilities |
| `fitsutils.py` | 635 | FITS file utilities |
| `names.py` | 261 | Naming conventions |
| `plotting.py` | 1,431 | Plotting utilities |
| `read.py` | 227 | File reading utilities |
| `write.py` | 180 | File writing utilities |

**Total Lines**: 3,104 lines of code

---

## Testing Strategy

### pytest Fixture Design

1. **Test Data Fixtures**:
   - Use existing `test/AstroPhotography/data/` directory
   - Create mock FITS files for deterministic testing
   - Create mock digital camera RAW files for testing RAW file processing
   - Use sample images with known characteristics

2. **Mocking Strategy**:
   - Use pytest-mock for external dependencies
   - Mock external tools (Astrometry.net, swarp, stiff)
   - Mock file I/O operations where appropriate

3. **Test Organization**:
   - Group tests by module (e.g., `core/test_ApProcess.py`, `api/test_grey.py`)
   - Use pytest fixtures for shared test setup
   - Follow naming convention: `test_<functionality>_<scenario>.py`

### Coverage Measurement Commands

```bash
# Install dependencies
pip install pytest pytest-cov coverage pytest-mock

# Run full test suite with coverage report
python -m pytest --cov=AstroPhotography --cov-report=term-missing test/

# Generate HTML coverage report
python -m pytest --cov=AstroPhotography --cov-report=html:htmlcov test/
# Open: doc/htmlcov/index.html in browser

# Run tests for specific module
python -m pytest --cov=AstroPhotography --cov-report=term-missing test/core/test_ApProcess.py -v

# Get per-file coverage breakdown
python -m pytest --cov=AstroPhotography --cov-report=xml:coverage.xml test/
# Then parse coverage.xml with coverage_report.py or similar tool

# Run tests with branch coverage
python -m pytest --cov=AstroPhotography --cov-branch test/

# Targeted coverage for specific module
python -m pytest --cov=AstroPhotography.core --cov-report=term-missing test/
```

---

## Implementation Priorities

In each phase consider what mocks or test fixtures could be shared among the
tests of that phase and begin by generating those.

### Phase 1: Utilities

1. **`config.py`** - Configuration management
2. **`logger.py`** - Logging utilities
3. **`util/check.py`** - Validation utilities
4. **`util/datautils.py`** - Data utilities
5. **`util/fitsutils.py`** - FITS utilities
6. **`util/names.py`** - Naming utilities
7. **`util/plotting.py`** - Plotting utilities
8. **`util/read.py`** - Read utilities
9. **`util/write.py`** - Write utilities

### Phase 2: RAW File Processing

10. **`RawConv.py`** - RAW conversion (extend existing tests)
11. **`api/grey.py`** - Grey conversion
12. **`api/rgb.py`** - RGB conversion
13. **`api/split.py`** - Channel splitting

### Phase 3: FITS Utility and API Modules

14. **`ApImArith.py`** - Image arithmetic
15. **`ApGradientToMask.py`** - Mask generation
16. **`ApMasterCal.py`** - Master calibration
17. **`ApQualitySummarizer.py`** - Quality assessment
18. **`ApFixBadPixels.py`** - Bad pixel correction
19. **`ApFixCosmicRays.py`** - Cosmic ray rejection
20. **`ApFixHoles.py`** - Hole repair
21. **`ApAstrometry.py`** - WCS solutions
22. **`ApMeasureBackground.py`** - Background measurement

### Phase 4: Main Pipeline Processsing Modules

23. **`ApProcess.py`** - Main orchestrator (3,865 lines)
   - Navigation functions
   - Resampling logic
   - Stacking operations

24. **`ApCalibrate.py`** - Calibration application
   - Bias/dark/flat application
   - Master calibration usage

25. **`ApFindStars.py`** - Star detection
   - PSF measurement
   - Source detection

---

## Test Coverage Measurement Workflow

### 1. Initial Assessment

The following commands are run from the base directory in the repository.

```bash
# Get baseline coverage across all modules
python -m pytest --cov=AstroPhotography --cov-report=term-missing test/

# Get detailed per-module coverage
python -m pytest --cov=AstroPhotography.core --cov-report=term-missing test/core/
python -m pytest --cov=AstroPhotography.api --cov-report=term-missing test/api/
python -m pytest --cov=AstroPhotography.util --cov-report=term-missing test/util/
```

### 2. Target Coverage Validation

```bash
# Check if targets are met (example: 80% line, 85% function, 75% branch)
python -m pytest --cov=AstroPhotography --cov-report=term-missing \
    --cov-branch --cov-report=term-missing:skip-covered test/

# Generate summary report
python -m coverage report --fail-under=80
python -m coverage report --show-missing --fail-under=85 --skip-covered
```

### 3. Coverage Dashboard

```bash
# Generate HTML report for manual inspection
python -m pytest --cov=AstroPhotography --cov-report=html --cov-report=term test/
# Open doc/htmlcov/index.html in browser
```

---

## Dependencies and Mocking

### External Dependencies to Mock

1. **Astrometry.net** - For WCS solutions
2. **Astromatic (swarp, stiff)** - For image resampling
3. **ccdproc** - For image processing operations
4. **astropy** - For FITS handling and WCS
5. **numpy** - For array operations (minimal mocking needed)

### Pytest Plugins to Use

- `pytest-mock` - For mocking external dependencies
- `pytest-fixture` - For fixture management
- `pytest-xdist` - For parallel test execution

---

## Test Organization Structure

```
test/AstroPhotography/
├── test_core.py              # Existing: RawConv tests
├── test_api.py               # Existing: API module tests
├── test_cli.py               # Existing: CLI tests
├── core/
│   ├── test_ApProcess.py     # Main processing class
│   ├── test_ApCalibrate.py   # Calibration operations
│   ├── test_ApFindStars.py   # Star detection
│   ├── test_ApFixBadPixels.py
│   ├── test_ApFixCosmicRays.py
│   ├── test_ApFixHoles.py
│   ├── test_ApAstrometry.py
│   ├── test_ApImArith.py
│   ├── test_ApGradientToMask.py
│   ├── test_ApMasterCal.py
│   ├── test_ApMeasureBackground.py
│   ├── test_ApMeasureStars.py
│   ├── test_ApQualitySummarizer.py
│   ├── test_RawConv.py       # Extend existing tests
│   ├── test_config.py        # Existing: Configuration tests
│   └── test_logger.py        # Existing: Logger tests
├── api/
│   ├── test_grey.py          # Grey conversion
│   ├── test_rgb.py           # RGB conversion
│   └── test_split.py         # Channel splitting
└── util/
    ├── test_check.py         # Validation utilities
    ├── test_datautils.py     # Data utilities
    ├── test_fitsutils.py     # FITS utilities
    ├── test_names.py         # Naming utilities
    ├── test_plotting.py      # Plotting utilities
    ├── test_read.py          # Read utilities
    └── test_write.py         # Write utilities
```

---

## Next Steps

1. **Confirm Coverage Targets** with stakeholder review
2. **Review Existing Tests** to understand current coverage gaps
3. **Identify Test Data Requirements** (sample FITS files, mock images)
4. **Set Up Test Infrastructure** (mock objects, fixtures)
5. **Begin Implementation** following priority phases above

---

## Status

A markdown file listing all the test function should be written to `doc/test_status.md`.
This should be updated as different phases of the test implementation are completed.

It should contain a table that lists the following columns

- Test file name
- test function name
- class/function name being tested
- status: one of NOT_YET_IMPLEMENTED, WORKING, FAILING, HOLD. The AI agent is responsible
  for assessing whethere the status is NOT_YET_IMPLEMENTED, WORKING, FAILING. Test in these
  states can be worked on by the agent. Only a human can set or unset HOLD status. In that
  state the AI agent should not work on the test.
- notes: If the test state is FAILING the AI agent should note in this column
  whether the test is failing because test fixtures or mocks are not yet sufficient, or
  whether the failure indicates a likely bug in the AstroPhotography module implementation
  itself.

A separate table should summarize the coverage statistics before and after each implementation
phase, with columns of Date/Time, Implementation Phase, Initial Line Coverage, Initial Function Coverage,
Initial Branch Coverage, Final Line Coverage, Final Function Coverage, and Final Branch Coverage.

## Notes

- When working on tests the AI agent can only alter test code in `./test/AstroPhotography`,
  but NOT the module implementation code in `./Astrophotography/` itself. 
- Tests should be deterministic and not require live data connections
- Use pytest fixtures for shared test setup and teardown
- Mock external dependencies to ensure test isolation
- Include both unit tests (individual functions) and integration tests (complete workflows)
- All tests should be runnable independently
- Tests should be organized in separate files per module for maintainability

## Check List

This lists the modules files that have some test function associated with them. It
does not imply they are fully tested or functional yet.

### Phase 1: Utilities

- [x] 1-1 config.py
- [x] 1-2 logger.py
- [ ] 1-3 util/check.py
- [ ] 1-4 util/datautils.py
- [ ] 1-5 util/fitsutils.py
- [ ] 1-6 util/names.py
- [ ] 1-7 util/plotting.py
- [ ] 1-8 util/read.py
- [ ] 1-9 util/write.py

### Phase 2: RAW File Processing

- [x] 2-1 RawConv.py
- [x] 2-2 api/grey.py
- [x] 2-3 api/rgb.py
- [x] 2-4 api/split.py

### Phase 3: FITS Utility and API Modules

- [ ] 3-1 ApImArith.py
- [ ] 3-2 ApGradientToMask.py
- [ ] 3-3 ApMasterCal.py
- [ ] 3-4 ApQualitySummarizer.py
- [ ] 3-5 ApFixBadPixels.py
- [ ] 3-6 ApFixCosmicRays.py
- [ ] 3-7 ApFixHoles.py
- [ ] 3-8 ApAstrometry.py
- [ ] 3-9 ApMeasureBackground.py

### Phase 4: Main Pipeline Processing Modules

- [ ] 4-1 ApProcess.py
- [ ] 4-2 ApCalibrate.py
- [ ] 4-3 ApFindStars.py



