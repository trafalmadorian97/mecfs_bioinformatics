I think eosinophil count is an excellent choice. But having looked at your existing correlation matrix and the Morrison et al. genetic factor analysis paper, I would spread the additions across a few different biological systems.

If I were adding six traits to your study, I would choose these.

| Priority | Trait | What I would hope to distinguish |
|---|---|---|
| 1 | Eosinophil count | Type 2 immunity and allergic disease |
| 2 | Reaction time | Cognitive processing and sensorimotor performance |
| 3 | Lymphocyte count | Lymphoid versus myeloid processes |
| 4 | BMI | Metabolic inflammation versus other immune processes |
| 5 | Device-measured sleep efficiency | Sleep continuity and regulation |
| 6 | Neutrophil count | Innate immunity and granulocyte biology |

There are a couple of particularly interesting reasons for these choices that emerge from your existing results.

## 1. What your current correlation matrix suggests

I extracted these values from the actual heatmap underlying your CT-LDSC study.

| Trait | DecodeME | Fibromyalgia | Multisite pain |
|---|---:|---:|---:|
| Asthma | 0.276 | 0.291 | 0.264 |
| CRP | 0.103 | 0.286 | 0.327 |
| Lupus | 0.251 | 0.145 | 0.052 |
| Seropositive RA | 0.148 | 0.263 | 0.255 |
| Schizophrenia | 0.325 | 0.154 | 0.073 |
| Educational attainment | 0.042 | −0.284 | −0.341 |
| EBV DNA | −0.005 | 0.120 | 0.170 |
| Migraine | 0.318 | 0.346 | 0.425 |

Three patterns particularly interest me.

- Asthma correlates remarkably similarly with all three conditions.
- Lupus and schizophrenia have substantially larger point estimates for DecodeME than for multisite pain.
- CRP, rheumatoid arthritis and educational attainment exhibit a somewhat opposite pattern, with stronger absolute correlations with pain.

These are descriptive patterns, and the differences need formal statistical testing. Nevertheless, they suggest several competing explanations that additional traits could help distinguish.

One particularly interesting detail is that asthma and lupus have an estimated genetic correlation of just 0.010 in your study, despite both correlating appreciably with DecodeME.

That makes me particularly interested in whether there are multiple genetically distinguishable immune contributions to ME/CFS.

## 2. Immune traits

### Eosinophil count

This would be my first addition overall.

A 2023 study of the shared genetic architecture of asthma and eosinophil counts found a genetic correlation of approximately 0.37 between eosinophil count and asthma in its independent TAGC validation analysis. It identified shared biology involving STAT6 and IL-4 signalling.

Interestingly, the authors did not find significant genetic correlations between asthma and neutrophil, monocyte or lymphocyte counts in their smoking-adjusted analysis.

This makes eosinophil count a particularly useful way to dissect your asthma finding.

| Hypothetical finding | Possible interpretation |
|---|---|
| Eosinophils correlate with all three conditions | Shared type 2 immune biology merits investigation |
| Eosinophils correlate preferentially with DecodeME | An allergic immune component more specific to ME/CFS |
| Eosinophils correlate with asthma but none of the three conditions | The asthma correlation may involve other components of asthma susceptibility |
| Eosinophils and several other leukocyte counts have similar correlations | Broader haematopoietic or immune regulation |

I would be careful about interpreting eosinophil count as a measure of mast cell activation. It is a useful genetically related phenotype for investigating that general area of biology, but it cannot establish a mast cell mechanism.

### Lymphocyte count

My second immune choice.

You already have several diseases involving adaptive immunity, including lupus, seropositive rheumatoid arthritis and IBD, alongside EBV DNA levels.

Lymphocyte count would provide a quantitative phenotype against which to compare these diseases.

I would be especially interested in whether GFA found a component involving DecodeME, lupus and lymphocyte count, with relatively little contribution from asthma or pain.

The limitation is that total lymphocyte count aggregates B cells, T cells and NK cells. It is also a measure of abundance rather than activation or function.

If there were sufficiently well-powered GWAS available, I would be even more interested in absolute counts of:

- CD19+ B cells
- CD8+ T cells
- NK cells

These could be particularly informative given the EBV hypothesis. I would check their GWAS power carefully before giving them priority over ordinary lymphocyte count.

### Neutrophil count

My third immune choice.

It gives you a comparison with lymphocytes and eosinophils, and should help distinguish more general myeloid biology from eosinophil-specific biology.

There is also a small DecodeME-specific motivation here. The DecodeME preprint discusses the chromosome 13 OLFM4 locus in connection with neutrophil biology. It would be interesting to see whether there was any corresponding genome-wide overlap.

### The GFA paper directly supports your proposal

Section 3.4 of the Morrison et al. GFA paper, which you already have locally, is remarkably relevant here.

They applied GFA to 30 blood composition traits and recovered 14 factors, including distinct factors primarily affecting:

- Eosinophils
- Neutrophils
- Lymphocytes
- Monocytes
- Basophils

They also found that accounting for sample overlap was essential to recovering that separation.

That is encouraging evidence for your proposed design, although recovering separate factors for blood cell production is easier than demonstrating that those factors contribute to ME/CFS.

I would start with absolute counts, avoiding percentages, neutrophil-to-lymphocyte ratio and total white blood cell count initially. These derived phenotypes introduce mathematical dependencies that complicate interpretation.

## 3. Objective neurological traits

### Reaction time — my strongest neurological recommendation

I find this particularly appealing because of the combination of your schizophrenia and educational attainment results.

Davies et al. (2018) conducted a reaction time GWAS in 330,069 UK Biobank participants. They reported:

- SNP heritability of 7.42%, with SE of 0.29 percentage points.
- Enrichment of gene associations involving expression across the cerebral cortex.
- Genetic overlap with schizophrenia, ADHD, bipolar disorder, sleep duration and several other phenotypes.

This is a well-powered, objectively measured behavioural phenotype that captures aspects of processing speed, attention, visual processing and motor response.

I would be interested in distinguishing three potential patterns.

| Possible genetic component | Traits that might help identify it |
|---|---|
| Cognitive performance | Reaction time, educational attainment |
| Neuropsychiatric susceptibility | Schizophrenia, DecodeME |
| Pain processing | Migraine, multisite pain, fibromyalgia |

The question is where reaction time falls relative to those patterns.

In particular, if a component shared by DecodeME and schizophrenia also affected objectively measured cognitive performance, that would give you a considerably more specific hypothesis to investigate.

There is an important caveat. A genetic propensity towards slower reaction time in the general population need not correspond to the acquired cognitive dysfunction experienced by ME/CFS patients.

### Device-measured sleep efficiency

You actually already have a particularly useful GWAS for this in the repo.

Portas et al. (2026) estimated four sleep phenotypes from wrist accelerometry in 80,013 UK Biobank participants.

| Trait | Particular interest |
|---|---|
| Sleep duration | Regulation of sleep quantity |
| Sleep efficiency | Sleep continuity |
| REM duration | Sleep architecture |
| NREM duration | Sleep architecture |

Your existing Portas asset definitions cover all four.

I would initially choose sleep efficiency. The authors estimated its SNP heritability at approximately 9% and its genetic correlation with sleep duration at 0.45. So these appear to capture appreciably different genetic influences.

If you have room for two sleep traits, I would choose sleep efficiency and sleep duration.

That pairing could help distinguish genetic susceptibility to disrupted sleep from genetic influences on how much people sleep.

I would defer REM and NREM duration, despite their more exciting neurological interpretations. The paper reports fairly modest agreement between its accelerometer-based sleep stage classification and polysomnography.

### Heart rate variability

A third possibility is ECG-derived resting heart rate variability, particularly RMSSD.

You already have:

- Syncope
- Diastolic blood pressure
- Heart rate recovery after exercise

Adding a resting measure of cardiac autonomic regulation would make this a more coherent group for factor analysis.

The interesting question would be whether a factor affecting syncope and DecodeME also affected cardiac autonomic physiology, or whether their shared genetic influences primarily tracked pain and other symptoms.

I would prioritize this below reaction time and sleep efficiency given the relatively weak heart rate recovery result in your current analysis.

## 4. An underrated addition — BMI

I think BMI might actually be one of the most informative additions to the entire study.

Your CRP results are intriguing:

| Trait | Genetic correlation with CRP |
|---|---:|
| DecodeME | 0.103 |
| Fibromyalgia | 0.286 |
| Multisite pain | 0.327 |

You currently speculate that the stronger CRP correlations could reflect undiagnosed autoimmune disease.

There is another plausible explanation worth testing. Genetic influences on adiposity could contribute to both chronic low-grade inflammation and pain susceptibility.

Importantly, Said et al. (2022), whose CRP GWAS you use, explicitly discuss their decision to leave BMI unadjusted in the GWAS.

You also already have a Pulit et al. BMI asset.

I would be particularly interested in whether GFA recovered something resembling:

- A component affecting BMI, CRP, fibromyalgia and multisite pain.
- A component affecting lupus, DecodeME and other immune traits.
- A component affecting asthma and eosinophils.

That would substantially refine the interpretation of the immune correlations, even if BMI itself had little genetic correlation with DecodeME.

## 5. One additional trait I would seriously consider — allergic rhinitis

If you wanted to lean more heavily into the immune question, I might substitute allergic rhinitis for neutrophil count in my initial six.

This would give you three complementary phenotypes:

- Asthma
- Allergic rhinitis
- Eosinophil count

There is considerable evidence of shared genetic susceptibility across allergic diseases.

The advantage for GFA is that you would now have two clinically distinct allergic diseases and an objectively measured cellular phenotype with which to identify a shared component.

That makes a factor involving type 2 immunity considerably easier to interpret than one defined by asthma alone.

## 6. How I would design the expanded GFA study

I would choose traits partly according to how well they help distinguish competing biological explanations.

With the proposed additions, your phenotype panel would look something like this. Bold indicates a proposed addition.

| Biological domain | Phenotypes |
|---|---|
| Pain and central sensory processing | Fibromyalgia, multisite pain, migraine |
| Cognitive and neuropsychiatric | Schizophrenia, educational attainment, reaction time |
| Sleep regulation | Sleep efficiency, optionally sleep duration |
| Autonomic and cardiovascular | Syncope, DBP, heart rate recovery |
| Allergic immunity | Asthma, eosinophils, optionally allergic rhinitis |
| Adaptive immunity | Lupus, seropositive RA, IBD, lymphocytes |
| Innate immunity | Neutrophils, CRP |
| Metabolic | BMI, CRP |
| Viral control | EBV DNA |
| Target phenotype | DecodeME |

These are hypotheses about biological domains. I would allow the factor analysis to discover quite different groupings.

I would also make three methodological choices.

1. Compare the entire correlation profile of each new trait. A trait having zero genetic correlation with DecodeME can still be extremely useful if it helps explain the correlation structure of fibromyalgia and pain.
2. Account carefully for UK Biobank sample overlap. This is particularly important for the objective quantitative traits, many of which were measured in substantially the same participants.
3. Check factor stability when adding or removing phenotypes. I would want to know whether a putative immune or neurological component of DecodeME persists across reasonable variations of the phenotype panel.

———

My personal preference would be to expand from 15 to 21 traits initially, using the six at the top of this answer.

Of those six, the three I'm most curious about are eosinophil count, reaction time and BMI. Each addresses a different unresolved feature of your existing results, and each could change the interpretation of those results even if its own correlation with DecodeME turned out to be approximately zero.