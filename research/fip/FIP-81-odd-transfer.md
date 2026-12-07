# Does one pulse forecast a long odd train?

Six FIP-37 ion files supplied 51 complete odd-length comparisons. The shortest eligible train was 7 pulses and the longest 8193. Coverage varied from 2 to 12 comparisons per file. Every matched table had positive transfer determinant. All recorded pure-X lengths, including isolated lengths that cannot form a full table, are listed in odd_transfer.json.

With equal weight per file, the mean absolute normalized-trace error was 0.16233 for nominal 90° and 0.34026 for the one-pulse angle. One file improved, four worsened and one tied within numerical precision (absolute difference below 1e-12). The improvement was in the file with only lengths 7 and 9. These are descriptive point estimates.

Long odd trains near a nominal quarter-turn are locally angle-sensitive, but that sensitivity also amplifies calibration error; at very long lengths many distinct angles give the same cosine. This comparison therefore argues against unqualified propagation of the single-pulse estimate. It does not identify whether counting noise, drift, model mismatch or a combination caused the loss. Different lengths may reuse numerator words; all forecasts from a file use the same calibration and baseline. Fifty-one comparisons are not fifty-one independent experiments.

Reproduce with odd_transfer.py and the hash-verified input directory specified in FIP-37. Next quantify the portion of the forecast error compatible with finite calibration counts under an explicit count model, reusing each circuit draw wherever its word recurs; repeated-time drift would require separate evidence.
