# Adaptive-Consensus-DET-MAS
Simulation codes for the manuscript "Adaptive Consensus Control for General Linear Multi-Agent Systems Based on Dynamic Event-Triggering", including leaderless and leader-follower consensus, comparative simulations, and communication topology analysis.
# Simulation code and minimal figure data

## Software
MWORKS.Syslab 2026a (x64), M-language environment (TyMLang).
These are M-language `.m` programs, not Syslab model/project files.
Run them from the Code directory in the Syslab M-language console.

## Folder contents
- `Code/`: 10 available M-language simulation programs.
- `Data/`: selected numerical values supporting the figures (not all intermediate solver outputs).
- `EXPERIMENT_NOTES.md`: numerical settings, data provenance and limitations.

## Run commands
Leaderless_01_Fig2_Fig3_ThresholdStudy
Leaderless_02_Fig4_Parameter_Preserved
LeaderFollower_01_Fig7_Fig8_ThresholdStudy
LeaderFollower_02_Fig9_Unified
LeaderFollower_03_Coupling_Fig10_Fig11
Comparison_01_Fig12_Fig13_Revised
Comparison_03_Fig15
Comparison_04_Fig16
Comparison_05_Fig18_Topologies
Sensitivity_01_Fig19

Use the default arguments to reproduce each program's *configured* experiment;
see its own source header for options and output filenames. These programs
typically write data/figures to the current working directory.

## Important status
The original data supplied with this package were produced by independent
numerical recomputation (primarily NumPy RK4), not by verified native execution
in MWORKS.Syslab. The M-language programs have not been run or tested here.
Some results and numerical parameters differ from the revised manuscript.
The standalone Fig. 14 source program is absent from the supplied archive;
a standalone Fig. 5 plotting script is also not supplied.

This is an *organized review candidate*, NOT a validated, ready-to-submit
claim of exact reproduction. Re-run and reconcile all relevant figures and
tables in MWORKS.Syslab 2026a before public submission.
