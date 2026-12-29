# Van Genuchten / ROSETTA-Based Available Water Storage (AWS) Modeling

Closed-form van Genuchten water-retention evaluation
([`van_genuchten()`](https://jjmaynard.github.io/soilSIM/reference/van_genuchten.md),
exported), Monte Carlo simulation of available water holding capacity
(AWHC) from
[`soilDB::ROSETTA()`](http://ncss-tech.github.io/soilDB/reference/ROSETTA.md)-derived
pedotransfer parameters
([`simulate_vg_aws()`](https://jjmaynard.github.io/soilSIM/reference/simulate_vg_aws.md),
internal), and depth-sliced available-water-storage summaries for a set
of soil components
([`compute_aws()`](https://jjmaynard.github.io/soilSIM/reference/compute_aws.md),
internal; call as `soilSIM:::compute_aws()`). These functions are
self-contained and depend on no other part of the package.
