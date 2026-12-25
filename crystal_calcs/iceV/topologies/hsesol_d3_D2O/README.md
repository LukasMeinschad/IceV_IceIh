# Ice V, D2O: IR frequency jobs (HSEsol-D3 / POB-TZVP, CRYSTAL 17)

Frequencies only: each job reads the converged H2O geometry of `../hsesol_d3/config_XXXXX/opt`
(EXTERNAL) and repeats FREQCALC + INTENS with all 28 H at 2.0141 amu (ISOTOPES), 30 cores.
The 8 lowest-energy topologies of the 35 symmetric (Cc) ones; the 315 P1 topologies are not included.

    ./submit_lanes.sh                      # all 8, 3 at a time (90 cores)
    ./submit_lanes.sh 3 225 325 180 161    # only the four lowest

Written by `graph_enumeration/make_isotope_jobs.py`. Experiment: Bertie & Whalley, J. Chem. Phys. 40,
1646 (1964), Table III and Fig. 4 (lower frame).
