# Liftover

In GWAS summary statistics files, genetic positions are expressed with respect to a genome reference assembly (also called a genome build).  There are three commonly used genome reference assemblies:

- The hg19 or GRCh37 assembly,
- The hg38 or GRCh38 assembly,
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

When such a correction of an orientation error has occurred between genome builds, the UCSC chain file must record  it in the relevant genomic intervals.  Then, when mapping variants in these genomic intervals, liftover algorithm must taken it into account, appropriately adjusting the relevant variants.



## Limitations of liftover




To be continued