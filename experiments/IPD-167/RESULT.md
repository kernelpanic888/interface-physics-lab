# IPD-167 — Middle signature robust to refined integration and new seeds
36 complete trajectories at 64 substeps, 72 fixed anchor recordings and 36 full state tables (108 hashes verified), 252 nonempty leaf extractions and 810 cycle fits. Nine matched layouts.

|Arm|D5|D20|Mean signed margin20|Joint weak/middle|Median H|Median direct|
|---|---:|---:|---:|---:|---:|---:|
|Measured|.79926|.47961|−.16814|9/9|−.14164|−.13483|
|Prior32 pooled .9|.79788|.47377|−.21537|9/9|−.24094|−.23380|
|Same seeds64|.80568|.45328|−.25217|8/9|−.23772|−.22820|
|New seeds64|.79659|.50629|−.20068|8/9|−.22798|−.22529|

All15 lag/ridge settings negative and stable in all18 folds in each refined arm. Median gains remain much closer to measured than previous rate1 H −.94438, with sample-to-sample trajectories not expected identical. Both frozen gates pass; exact agreement on each graph is not claimed. New seeds shift mean middle D upward, and one graph in each arm fails the joint criterion. Continue exact states to strong anchor using 64 substeps and fixed observation schedule. No hardware parameter identification.
