# Table S12. The main comparisons

**Table S12.** The main comparisons. Differences are paired per-complex differences in macro-AUPRC, TCR-IMAP minus
the named method, with intervals and p values from a bootstrap over the 69 TCR clusters, 20,000 resamples at seed 42;
n = 174 complexes in every row. The first row is the **predeclared primary comparison** of this study and is
unresolved at this sample size. The remaining rows are **secondary and unadjusted**. This table was Table 2 of
earlier versions of the main text; every row is stated in the Results with its effect size, confidence interval and
p value, and the full benchmark, every method under every protocol, is Table S1.

| Comparison | Task | Protocol | Δ macro-AUPRC | 95 % CI | p | Interpretation |
|---|---|---|---|---|---|---|
| TCR-IMAP vs Struct-TCS | per-residue | tcr70 | +0.0312 | [−0.0049, +0.0650] | 0.088 | **predeclared primary comparison.** Unresolved: the interval spans a disadvantage and an advantage more than twice the estimated difference |
| TCR-IMAP vs pair-frequency prior | pairwise | tcr70 | +0.0507 | [+0.0215, +0.0841] | < 0.001 | secondary, unadjusted; TCR-IMAP higher on 112 of 174 complexes |
| TCR-IMAP vs TEIM-Res | pairwise | tcr70 | +0.0873 | [+0.0592, +0.1149] | < 0.001 | secondary, unadjusted; TCR-IMAP higher on 143 of 174 complexes |
| TCR-IMAP vs Struct-TCS | per-residue | random | −0.0030 | [−0.0227, +0.0207] | 0.798 | secondary, unadjusted; no difference is detected where train/test similarity is unrestricted |
