Candidate shared reviewer engine, not adopted into any frozen experiment.
The original repository and two working forks differ only in generator guard
(E1) and the landmark cap (E4). Candidate retains both changes and recognizes
optional landmark_end only when explicitly requested; base config unchanged.
The automated proof checks full merged configuration equality for every
original main/review scenario, 4 fixed-grid scenarios, and 24 variant scenarios.
Eight focused tests passed. This is not evidence of exact numerical replay.
Before final code deposit, rerun targeted seeds in candidate with fixed
environment, compare scientific record values against each frozen fork,
document any discrepancies. Add fully formatted/deduplicated pilot runners
and reviewer master scripts, data dictionary and README.txt. Do not overwrite
or resume existing frozen run directories using this candidate.
