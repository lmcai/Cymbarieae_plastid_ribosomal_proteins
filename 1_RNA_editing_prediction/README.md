# RNA editing prediction with PREPACT

We used PREPACT to predict C to U RNA editing in the plastid genome. The prediction was filtered to include only positive hits in >60% of the reference species. This criteria is lower than the 70% default, but will more aggressively mask potencial editing sites and thus generate more conservative dN/dS estimations.

To do this, use the PREPACT web server to complete the protection. Download the resulting website as html file, and then use the following script to generate a summary csv from the html file. All PREPACT output html files are in `PREPACT_output.zip`

Usage:
```
python prepact_output_process.py PREPACT3_Triaenophora_shennongjiaensis.html Triaenophora_shennongjiaensis
```
