# Note: equilibrium constants of PYK and KGD in an earlier balancing run (found 2026-11-13)

`e_coli_noor_2016_plus_overflow_oxa_internal_balanced_kinetics_preprocessed_data.tsv` contains the
equilibrium constants of PYK_R00200 and KGD_R08549 1000 times too large (e.g. 22335814 instead of
22335.814; standard concentration 1 mM). They come from a version of the E. coli Noor 2016 data file
in which the decimal points had been lost (spreadsheet save with German locale settings). The
balanced model `e_coli_noor_2016_plus_overflow_oxa_internal_balanced_kinetics.tsv` in this folder was
computed from these data and is affected.

The files in this folder are kept unchanged as an older version. The current model in the folder
above (`../e_coli_noor_2016_plus_overflow_oxa_internal_balanced_kinetics.tsv`, with
`../e_coli_noor_2016_kinetic_data_modified.tsv`) uses the correct values.

Found 2026-11-14: the same preprocessed data file also contains 8 further values 1000 times too large (KM of
ZWF for NADP+, NADPH, G6P, 6PGL; KM of GAP for NADH; KM of CSN for citrate; KM of PGM for 2PG; product kcat of
PDH), with the same cause. The data file used for the current model (`../e_coli_noor_2016_kinetic_data_modified.tsv`)
has the correct values.
