# Differential Expression and Multiple Comparisons
## Biological versus technical variability
The t-test takes into account within population variability. In experimental biology, this variability can be divided into two main classes: technical and biological. <br>

In general, the variability we observe across biological units, such as individuals, within a population is referred to as biological. We refer to the variability we observe across measurements of the same biological unit, such a aliquots from the same biological sample, as technical. Because newly developed measurement technologies are common in genomics, technical replicates are used many times to assess experimental data. By generating measurements from samples that are designed to be the same, we are able to measure and assess technical variability. We also use the terminology biological replicates and technical replicates to refer to samples from which we can measure biological and technical variability respectively. <br>

It is important not to confuse biological and technical variability when performing statistical inference as the interpretation is quite different. For example, when analyzing data from technical replicates, the population is just the one sample from which these come from as opposed to more general population such as healthy humans or control mice.

### Simple T-Tests Code:
```R
library(genefilter)
rowttests(assay_data, grouping_factor)
```
