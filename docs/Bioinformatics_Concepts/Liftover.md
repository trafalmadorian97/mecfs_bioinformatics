# Liftover

In GWAS summary statistics files, genetic positions are expressed with respect to a genome reference assembly (also called a genome build).  There are three commonly used genome reference assemblies:

- The hg19 or GRCh37 assembly,
- The hg38 or GRCh38 assembly[@schneider2017evaluation],
- The Telomere-to-Telomere (T2T) assembly.

Sometimes, we need to convert summary statistics from one assembly to another.  This can be because a post-GWAS tool only accepts summary statics that use a specific assembly, or because we wish to jointly analyze two sets of summary statistics that use different assemblies.  

The process of converting summary statistics between assemblies is known as liftover.


## UCSC Chain Liftover

One popular liftover algorithm is UCSC's chain-based liftover.  

### Core algorithm

The UCSC algorithm is based on chain files.  There is one chain file for each possible ordered pair of source and destination genome reference assemblies.  

In the standard case, a chain file consists of a list of paired genomic intervals. Each pair has one intervals  from the source genome build and one from the destination genome build.  UCSC liftover simply maps variants from each source interval to its corresponding destination interval.  Variants that do not lie in any source interval or which cross source interval boundaries are discarded. The principle is illustrated in the diagram below:


{{
static_img_embed(src="docs/_figs/liftover_chain_blocks.svg", width="100%")
}}



### Flipped segments

Historically, reference genome assemblies have been constructed by stitching together a large number of short DNA reads.  DNA is double-stranded, so such short reads can originate either from forward strand or from the complementary reverse strand.  Since the reads have no inherent strand labels, a read's strand must be inferred from its overlap with neighboring strands.  If overlap is low or non-existent, the wrong strand can be inferred, so that in the relevant region the genome reference assembly contains the reverse complement of the true sequence.  Such orientation errors are known to have occurred numerous times in the construction of the hg19 assembly, and to have been corrected in hg 38.  The diagram below illustrates:


{{
static_img_embed(src="docs/_figs/liftover_orientation_error.svg", width="100%")
}}

When such a correction of an orientation error has occurred , the UCSC chain file must record  it in the relevant genomic intervals.  Then, when mapping variants in these genomic intervals, liftover algorithm must take it into account, appropriately complementing and adjusting the relevant variants.



## Limitations of liftover


When a liftover algorithm converts a set of GWAS summary statistics from reference assembly A to reference assembly B, the resulting summary statistics will not be identical to what would have been produced if they had originally been generated with reference assembly B.  One reason for this is that certain raw DNA reads produced by the underlying sequencing instrument may map unambiguously against reference assembly A but ambiguously against reference assembly B or vice versa.  Thus, the reads may be kept when a GWAS in called with one assembly but discarded when the reads are called with the other assembly. Schneider et al.[@schneider2017evaluation] illustrate this phenomenon via paralogous sequences that were corrected in the move from hg19 to hg38.  This kind issue means that summary statistics produced via liftover against an assembly will always be an imperfect approximation of what would have been produced if the GWAS were called against that assembly originally.



To be continued