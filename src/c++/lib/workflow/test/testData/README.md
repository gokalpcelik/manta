Expected results of the workflow code.

The inputs are synthetic. Every `expected` / output file was produced by the Python 2.7
code of the official manta 1.6.0 release (`lib/python` and `libexec/*.py`), so the unit
tests check that the C++ port behaves identically. These files should only change if a
deliberate behaviour change is made.

To check a larger set of cases of the same layout, set `MANTA_WORKFLOW_TEST_DATA` to its
directory and run `manta_unit_test_workflow`.
