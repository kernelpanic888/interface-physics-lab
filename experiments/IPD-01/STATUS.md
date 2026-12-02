# IPD-01 status
## Verified
Four unit tests passed on Python 3.13.5 / NumPy 2.3.5 in the assistant execution environment. Tested source was retrieved from the private repository; Git blob hashes of the local test copies matched commit 75fef39f10c3e52c751881724a095b81af2a2aad:
- src/baseline.py: 3263ffb084bee973fbbd01c9da1351ac9dca8aeb
- src/detector.py: 045630d010aaeec007333f9a4ceaeba5cfe520be
- tests/test_detector.py: e40849c7bd176f4c67150f72bae5d51421bdaebd

Test names: test_lags, test_no_cross_channel_features, test_threshold, test_zero_and_shift. All passed. Pinned dependency environment and end-to-end loader/evaluator are not yet verified.

Zenodo record 3521009 confirms the archive MD5 values already present in src/inspect_data.py. Local archive bytes have not been verified. User reports both archives downloaded on their Mac (Finder screenshot).

## Local execution
From the repository root, run `bash scripts/run_local.sh` (defaults to ~/Downloads). Use Python 3.11 if available (PYTHON=python3.11). This links archives without duplicating them, verifies checksums, runs unit tests, extracts and inspects data. The optional local reader is imported if found in Downloads. The script does not push or publish anything. Review index zero discrepancy in the protocol before evaluating; no empirical results yet. The explicit confirmation flag is only appropriate once source metadata/index have been checked.

## Outstanding
- Check archive hashes and actual record shape/delimiter.
- Reconcile zero-coupling label discrepancy.
- Run physical-data benchmark and assess negative as well as positive results.
- Import the exact standalone HTML reader and commit after review.
