# Liftover

In a GWAS summary statistics file\, variant effect data is stored in a tabular format.  For example,


|   CHROM |   GENPOS | ALLELE0   | ALLELE1   |    A1FREQ |         BETA |     LOG10P |
|--------:|---------:|:----------|:----------|----------:|-------------:|-----------:|
|       5 | 90000126 | G         | A         | 0.0154907 |  0.0388003   | 0.346247   |
|       5 | 90002604 | T         | TG        | 0.16074   | -0.000160003 | 0.00323221 |
|       5 | 90002963 | G         | C         | 0.0109188 | -0.0368269   | 0.257525   |
|       5 | 90003830 | G         | A         | 0.160737  | -0.00019273  | 0.0038963  |


The genomic position column (**GENPOS**) expresses positions with respect to a genome reference assembly (also called a genome build).  There are three commonly used genome reference assemblies:

- The hg19 or GRCh37 assembly,
- The hg38 or GRCh38 assembly[@schneider2017evaluation],
- The Telomere-to-Telomere (T2T) assembly.

Sometimes, we need to convert summary statistics from one assembly to another.  This can be because a tool only accepts a specific assembly, or because we wish to jointly analyze two sets of summary statistics that use different assemblies.  

Conversion of summary statistics between assemblies is known as **liftover**.


## UCSC Chain Liftover

One popular liftover algorithm is UCSC[^UCSC] chain liftover.  

### Core algorithm

The algorithm is based on chain files.  There is one chain file for each possible pair of source and destination genome reference assemblies.  

In the standard case, a chain file consists of a list of paired genomic intervals, or "blocks". Each pair has one block from the source assembly and one from the destination assembly.  UCSC liftover simply maps variants from each source block to its corresponding destination block.  Variants that do not lie in any source block or which cross source block boundaries are discarded. The principle is illustrated in the diagram below:


{{
static_img_embed(src="docs/_figs/liftover_chain_blocks.svg", width="100%")
}}



### Flipped segments

Historically, reference genome assemblies were constructed by stitching together a large number of short DNA reads.  DNA is double-stranded, so such short reads can originate either from forward strand or from the complementary reverse strand.  Since the reads have no inherent strand labels, a read's strand must be inferred from its overlap with neighboring strands.  If overlap is low or non-existent, the wrong strand can be inferred.  In this case, the relevant region the genome reference assembly will contain the reverse complement of the true sequence.  Such orientation errors are known to have occurred numerous times in the construction of the hg19 assembly, and to have been corrected in hg 38.  The diagram below illustrates:

{{
static_img_embed(src="docs/_figs/liftover_orientation_error.svg", width="100%")
}}

When such a correction of an orientation error occurs, the UCSC chain file must record it in the relevant genomic intervals.  When mapping variants in these genomic intervals, liftover algorithm must take it into account, appropriately complementing, reversing, and re-positioning the relevant variants.



## Limitations of liftover


When a liftover algorithm converts a set of GWAS summary statistics from reference assembly _A_ to reference assembly _B_, the resulting summary statistics will not be identical to what would have been produced if they had originally been generated with reference assembly _B_.  One reason for this is that certain raw DNA reads produced by the underlying sequencing instrument may map unambiguously against reference assembly _A_ but ambiguously against reference assembly _B_.  Such reads may be kept when a GWAS in called with assembly _A_ but discarded when the reads are called with _B_. Schneider et al.[@schneider2017evaluation] document this phenomenon occurring as a consequence paralogous sequences that were corrected in the move from hg19 to hg38.  A corollary is that summary statistics produced via liftover against an assembly will always be an imperfect approximation of what would have been produced if the GWAS were called against that assembly directly.



To be continued


[^UCSC]:  Originating at the University of California, Santa Cruz Genomics Institute.