
#### How to run in dryrun mode

We will illustrate this mode, which requires running the same `get_pangenes.pl` command three times, with the test data:

    perl get_pangenes.pl -d ../files/test_rice -m dryrun

During the **first command** input files are uncompressed and checked, 
and `dryrun.txt` file is created, which contains a series of command you should run in your system,
possibly in parallel:

```
# results_directory=plant-scripts/pangenes/test_rice_pangenes
# parameters: MINGFFLEN=100 GFFACCEPTEDFEATS=gene,mRNA,transcript,exon,CDS GFFVALIDGENEFEAT=gene,mRNA,transcript

# checking input files...
# uncompressing ../files/test_rice/Oryza_indica.ASM465v1.chr1.fa.gz
# ../files/test_rice/Oryza_indica.ASM465v1.chr1.fa.gz 45.84MB genes=5292 non-valid=0
# uncompressing ../files/test_rice/Oryza_nivara_v1.chr1.fa.gz
# ../files/test_rice/Oryza_nivara_v1.chr1.fa.gz 41.54MB genes=5143 non-valid=0
# uncompressing ../files/test_rice/Oryza_sativa.IRGSP-1.0.chr1.fa.gz
# ../files/test_rice/Oryza_sativa.IRGSP-1.0.chr1.fa.gz 42.56MB genes=5271 non-valid=0

# 3 genomes, 15706 genes

# EXIT: check the list of pending commands at plant-scripts/pangenes/test_rice_pangenes/dryrun.txt
contrera@bioinforport2ubuntu:~/github/plant-scripts/pangenes$ 
```
In this 1st step `dryrun.txt` contains several `_cut_sequences.pl` jobs:

    plant-scripts/pangenes/_cut_sequences.pl -sp Oryza_indica.ASM465v1.chr1 -fa plant-scripts/pangenes/test_rice_pangenes/_Oryza_indica.ASM465v1.chr1.fna -gf plant-scripts/pangenes/test_rice_pangenes/_Oryza_indica.ASM465v1.chr1.gff -p plant-scripts/pangenes/bin/gffread/gffread -l 100 -o plant-scripts/pangenes/test_rice_pangenes > plant-scripts/pangenes/test_rice_pangenes/_Oryza_indica.ASM465v1.chr1.fa.gz.queue
    plant-scripts/pangenes/_cut_sequences.pl -sp Oryza_nivara_v1.chr1 -fa plant-scripts/pangenes/test_rice_pangenes/_Oryza_nivara_v1.chr1.fna -gf plant-scripts/pangenes/test_rice_pangenes/_Oryza_nivara_v1.chr1.gff -p plant-scripts/pangenes/bin/gffread/gffread -l 100 -o plant-scripts/pangenes/test_rice_pangenes > plant-scripts/pangenes/test_rice_pangenes/_Oryza_nivara_v1.chr1.fa.gz.queue
    plant-scripts/pangenes/_cut_sequences.pl -sp Oryza_sativa.IRGSP-1.0.chr1 -fa plant-scripts/pangenes/test_rice_pangenes/_Oryza_sativa.IRGSP-1.0.chr1.fna -gf plant-scripts/pangenes/test_rice_pangenes/_Oryza_sativa.IRGSP-1.0.chr1.gff -p plant-scripts/pangenes/bin/gffread/gffread -l 100 -o plant-scripts/pangenes/test_rice_pangenes > plant-scripts/pangenes/test_rice_pangenes/_Oryza_sativa.IRGSP-1.0.chr1.fa.gz.queue

Once you complete these jobs, for instance on cloud coumputing, you should get three ´.queue´ files that you sould check to make sure the jobs completed successfully:

    test_rice_pangenes/_Oryza_indica.ASM465v1.chr1.fa.gz.queue
    test_rice_pangenes/_Oryza_nivara_v1.chr1.fa.gz.queue
    test_rice_pangenes/_Oryza_sativa.IRGSP-1.0.chr1.fa.gz.queue

In this case, these files should indicate the number of cDNA and CDS sequences cut from input files.

We shall now move to the **second command**, which checks the initial parsing jobs, indexes genomes one by one and stops when pairwise genome alignments are to be computed. As in the previous step you should now have a few `*.index.queue` files summarizong the indexing outcome.

In this 2nd step `dryrun.txt` contains several `_collinear_genes.pl` jobs with as many CPU cores as set with parameter -n; these jobs are the most demanding computationally and should be performed in parallel if possible. Each of these requires Whole Genome Alignments (WGA) to be computed, which will take long and consume RAM, and eventually will produce `*.alg*queue` files that can be used to inspect any errors that might have occurred. The raw alignment files can be found in subfolder `tmp/`.

In the 3rd and final step clusters of collinear genes/pangenes are computed and a log file (ie `Oryza_nivara_v1chr1_alltaxa_2neigh_algMmap_.queue`) contains the log of this last task.

