# Glossary (in my own words)

Terms get added as we meet them. Definitions written by me after each check question.

| Term | My definition | Stage met |
|------|---------------|-----------|
| RNA-seq blind spot | RNA-seq only sees genes that are switched on (expressed). A mutation in a silent gene, in a gene with too few reads, or on the copy of a gene that isn't expressed (allele-specific expression) looks "absent" even if it is there. | 0 |
| Cell line | Cells from one tumor grown in dishes forever; every vial of a line should trace back to that one tumor (like a sourdough starter). | 1 |
| Germline variant | DNA difference inherited from parents, in every cell of the mouse. Shared germline = same mouse strain, NOT same tumor. | 1 |
| Somatic mutation | New mutation arising in one cell during life (e.g. from a carcinogen); only that cell's descendants carry it. The tumor's fingerprint. | 1 |
| Exome sequencing | Reads DNA of all protein-coding genes, switched on or not. | 1 |
| RNA-seq | Reads messages (RNA) of switched-on genes only. | 1 |
| VCF | Table of where a sample differs from the reference genome: chrom, position, ref base, alt base, read evidence. | 1 |
| Founding mutations | Mutations present in the original tumor cell; copied into every descendant, so all true samples of a line share them (same typos in copies from one printing plate). | 1 |
| Matched normal | Healthy tissue (e.g. blood) from the same individual. Anything found in both tumor and matched normal is germline, not somatic. Without one you must filter against a germline database instead. | 2 |
| Tumor purity | Fraction of a tumor sample that is actually cancer cells. The rest is host immune/stromal cells, which dilute the tumor's mutation signal. Cultured cells are ~100% pure. | 2 |
| Read | One short stretch of letters (~150) that the sequencing machine reports. An experiment makes tens of millions, in no order. | 3 |
| Alignment | Finding where in the 2.7-billion-letter genome each read came from. | 3 |
| Index | A pre-built lookup structure that makes alignment fast, like the index at the back of a book. | 3 |
| Exon / intron | Exons are the meaningful pieces of a gene; introns are filler between them, cut out when the cell makes RNA. | 3 |
| Splicing | The cell cutting out introns and gluing exons together. Why RNA reads can straddle two distant genome positions. | 3 |
| Splice-aware aligner | An aligner (HISAT2) that can split one read across two exons. A plain aligner would discard those reads. | 3 |
| BAM / CRAM | Files of aligned reads. CRAM is smaller because it stores only differences from the reference, so it needs the reference genome to be readable. | 3 |
| Alignment rate | Share of reads that found a home in the genome. ~95% is healthy; low means contamination or wrong species. | 3 |
| Joint calling | Examining all samples together at every variant position, so "no mutation here" is distinguishable from "never looked here". | 4 |
| VAF (variant allele fraction) | Of the reads covering a position, the share carrying the mutation. Low VAF can mean few tumour cells, not a weak mutation. | 4 |
| Jaccard index | Of all variants seen in either of two samples, the fraction seen in both. 1 = identical, 0 = nothing shared. | 6 |
| Missense vs nonsense | Missense swaps one amino acid; nonsense cuts the protein short. The conjecture predicts nonsense Apc mutations only in the fourth tumour. | 5 |
| Mutation spectrum | The mix of letter-swaps (C>A, C>T, ...) in a tumour. Different carcinogens favour different swaps, so it acts as a chemical fingerprint. | 7 |
| Pyrimidine convention | Writing every mutation from the C or T side, because G>T on one DNA strand is the same event as C>A on the other. | 7 |
