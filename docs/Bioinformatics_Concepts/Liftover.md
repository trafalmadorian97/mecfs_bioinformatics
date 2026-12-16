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

In the standard case, a chain file consists of a list of paired genomic intervals: one from the source genome build and one from the destination genome build.  UCSC liftover simply maps variants from each source interval to its corresponding destination interval.  Variants that do not lie in any source interval or which cross source interval boundaries are discarded.


### Accounting for flipped segments



## Limitations of liftover
