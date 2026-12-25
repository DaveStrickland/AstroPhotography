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
| 1-9 logger.py | [x] |

## Phase 2: RAW File Processing

| File | Checkbox |
|------|----------|
| 2-1 RawConv.py | [x] |
| 2-2 api/grey.py | [x] |
| 2-3 api/rgb.py | [x] |
| 2-4 api/split.py | [x] |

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

This is master listing all the test files and functions.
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
| test_config.py | YamlConfigTest.test_init | YamlConfig | FAILING | Missing 'files' fixture |
| test_config.py | YamlConfigTest.test_load | YamlConfig | FAILING | Missing 'files' fixture |
| test_logger.py | LoggerTest.test_init | Logger | WORKING |  |
| test_logger.py | LoggerTest.test_log_info | Logger | WORKING |  |
| test_logger.py | LoggerTest.test_log_error | Logger | WORKING |  |
| test_api.py | GreyTest.test_convert | api.grey.convert | WORKING |  |
| test_api.py | RGBTest.test_convert | api.rgb.convert | WORKING |  |
| test_api.py | SplitTest.test_convert | api.split.convert | WORKING |  |
| test_cli.py | CLITest.test_split_command | cli.split | WORKING |  |
| test_cli.py | CLITest.test_grey_command | cli.grey | WORKING |  |
| test_cli.py | CLITest.test_rgb_command | cli.rgb | WORKING |  |
| test_cli.py | CLITest.test_whitebalance_command | cli.whitebalance | WORKING |  |
| test_cli.py | CLITest.test_info_command | cli.info | WORKING |  |
| test_core.py | RawConvTest.test_split | RawConv.split | WORKING |  |


## Coverage Statistics

To be updated after each phase implementation:

| Date/Time | Phase | Current Line Coverage | Current Function Coverage | Current Branch Coverage |
|-----------|-------|----------------------|---------------------------|------------------------|
| 2026-12-25 18:51 | Baseline | 13% | N/A | N/A |