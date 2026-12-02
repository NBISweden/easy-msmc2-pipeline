# MSMC2 test input

`PUN-R.LG4_1.multihetsep.txt` and `PUN-R.LG4_2.multihetsep.txt` are MSMC2 input files
(`generate_multihetsep.py` format) for five *Diplacus puniceus* individuals of the red
ecotype (PUN-R-ELF, PUN-R-JMC, PUN-R-LH, PUN-R-MT, PUN-R-UCSD, haplotypes 0-1 to 8-9),
on the two longest contigs of the BioVAT test reference (`M_aurantiacus_v1_splitline_ordered.fasta`, contigs LG4_1, LG4_2 and LG4_3).

They were made with the test profile of
[easy-msmc2-pipeline](https://github.com/NBISweden/easy-msmc2-pipeline) (minimap2,
bcftools consensus calls, msmc-tools `bamCaller.py` coverage masks, masks intersected,
`--as_phased`) from the pgip-data tiny reads, on the region as one 100 kb sequence (LG4),
and the positions were then moved to the split contigs LG4_1 and LG4_2.

The region is far too short for meaningful estimates; use these files only to test that
MSMC2 runs.
