# RNA editing prediction with PREPACT

We used [PREPACT](http://www.prepact.de/prepact-main.php) to predict C to U RNA editing in the plastid genome. We applied 1e-5 evalue threshold for BLAST and 30% filtering threshold (default setting in PREPACT). We then filtered the prediction result to include only positive hits present in >60% of the reference species.

To do this, use the PREPACT web server to complete the protection. Download the resulting website as html file, and then use the following script to generate a summary csv from the html file. All PREPACT output html files are in `PREPACT_output.zip`

Usage:
```
python prepact_output_process.py PREPACT3_Triaenophora_shennongjiaensis.html Triaenophora_shennongjiaensis
```
