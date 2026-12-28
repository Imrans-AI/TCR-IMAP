# Table S11. The five partitioning protocols

**Table S11.** The five frozen partitioning protocols, what each holds out, what it controls and the caveat that
attaches to it. This table was Table 1 of earlier versions of the main text; Section II-B of the article states every
protocol, what it holds out and its caveat in prose, and this table adds the fold and coverage counts. Fold
assignments were frozen before any model was trained under them and were never regenerated. *Evaluated* counts the
complexes in folds of at least three test complexes; the allele and intersection protocols reach only 64 and 30 of
the 174 because 108 complexes carry no parsed allele annotation. The protocols probe different distribution shifts on
different subsets and **are not a ranking by strictness**. Each caveat is given with its fold-level counts in
Supplementary Note S3, and every fold's composition in Table S4.

| Protocol | Folds | Evaluated | What is held out | What it controls | Caveat |
|---|---|---|---|---|---|
| random | 5 | 174 of 174 | complexes, at random | nothing; the reference point against which the others are read | **Inflated by construction.** Near-duplicate receptors fall on both sides of the split, so its values are not an estimate of performance on an unseen receptor |
| intersection (legacy) | 3 | 30 of 174 | complexes at the intersection of a held-out cluster and a held-out allele group | partially, on both sides | **Not a double holdout.** All non-test complexes remain in training, so the held-out groups are still seen and no claim about jointly unseen clusters and alleles is supported. Retained for continuity with earlier work; no corrected replacement was built |
| allele-annotation holdout | 5 (1 dropped, n < 3) | 64 of 174 | MHC alleles, by their parsed annotation | MHC-side redundancy, as far as the annotation allows | **Holds out annotation, not MHC sequence.** The 84-residue window takes only 28 distinct values across the 174 complexes, and the 108 complexes carrying no annotation never leave training |
| temporal | 1 | 60 of 174 | complexes deposited on or after 1 January 2020 | shift over time, prospective-style | a single split, not a cross-validation |
| tcr70 | 5 | 174 of 174 | whole TCR clusters at a similarity ratio of 0.70 | TCR-side redundancy; zero train/test cluster overlap in every fold | **The primary protocol**, carrying the predeclared comparison. Maximum train/test similarity 0.696, and no test complex above 0.90 under any of the three sequence definitions |
