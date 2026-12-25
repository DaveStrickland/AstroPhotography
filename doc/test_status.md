# Test Status

This file tracks the implementation status of test functions for each file in Phases 1 through 4 of the test improvement plan.

## Phase 1: Utilities

| File | Checkbox |
|------|----------|
| 1-1 config.py | [ ] |
| 1-2 util/check.py | [ ] |
| 1-3 util/datautils.py | [ ] |
| 1-4 util/fitsutils.py | [ ] |
| 1-5 util/names.py | [ ] |
| 1-6 util/plotting.py | [ ] |
| 1-7 util/read.py | [ ] |
| 1-8 util/write.py | [ ] |
| 1-9 logger.py | [ ] |

## Phase 2: RAW File Processing

| File | Checkbox |
|------|----------|
| 2-1 RawConv.py | [ ] |
| 2-2 api/grey.py | [ ] |
| 2-3 api/rgb.py | [ ] |
| 2-4 api/split.py | [ ] |

## Phase 3: FITS Utility and API Modules

| File | Checkbox |
|------|----------|
| 3-1 ApImArith.py | [ ] |
| 3-2 ApGradientToMask.py | [ ] |
| 3-3 ApMasterCal.py | [ ] |
| 3-4 ApQualitySummarizer.py | [ ] |
| 3-5 ApFixBadPixels.py | [ ] |
| 3-6 ApFixCosmicRays.py | [ ] |
| 3-7 ApFixHoles.py | [ ] |
| 3-8 ApAstrometry.py | [ ] |
| 3-9 ApMeasureBackground.py | [ ] |

## Phase 4: Main Pipeline Processing Modules

| File | Checkbox |
|------|----------|
| 4-1 ApProcess.py | [ ] |
| 4-2 ApCalibrate.py | [ ] |
| 4-3 ApFindStars.py | [ ] |

## Status Legend

- [ ] NOT_YET_IMPLEMENTED
- [ ] WORKING
- [ ] FAILING
- [ ] HOLD

### Status Notes

- **NOT_YET_IMPLEMENTED**: Test has not been written or is incomplete.
- **WORKING**: Test code is being actively implemented
- **FAILING**: Test code exists but is failing (check notes for details)
- If status is **HOLD** then the AI should not work on the test. The AI agent is not allowed to alter the status if it is HOLD, only the human user can set or alter it.

## Test Function Summary

This is maste listing all the test files and functions.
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

| Test File | Test Function | Module.Function Under Test | Status | Notes |
| --------- | ------------- | -------------------------- | ------ | ----- |


## Coverage Statistics

To be updated after each phase implementation:

| Date/Time | Phase | Initial Line Coverage | Initial Function Coverage | Initial Branch Coverage | Final Line Coverage | Final Function Coverage | Final Branch Coverage |
|-----------|-------|----------------------|---------------------------|------------------------|---------------------|-------------------------|----------------------|
