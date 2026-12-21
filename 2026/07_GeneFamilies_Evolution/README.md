# GENE FAMILIES EVOLUTIONARY ANALYSES

## INTRO

Evolutionary studies of gene families have become increasingly common in recent years. For example, almost all genome papers include gene family expansion/contraction analyses. Indeed, an enormous number of changes in family size can occur even between closely related organisms. These changes are of great interest, as even the gain or loss of single genes has been implicated in adaptive divergence between species. In addition, large contractions and expansions of gene families are generally attributed to natural selection.

One of the most popular software programs is **[CAFE](https://academic.oup.com/bioinformatics/article/22/10/1269/237347)**, even though other approaches based on gene and species trees exist. It analyzes changes in gene family size while accounting for phylogenetic history and provides a statistical foundation for evolutionary inferences. The program uses a birth-and-death process to model gene gain and loss across a user-specified phylogenetic tree. The distribution of family sizes generated under this model can provide a basis for assessing the significance of observed family-size differences among taxa. In brief, CAFE estimates ancestral states of gene families by comparing tip states (one continuous state for each gene family).

---

## PREPARING THE DATA

Preparing the data for CAFE is tedious. Fortunately, Orthofinder already provide us with the Orthogroup table, which is almost in the correct format. Just make sure the species names match between the Orthogroup table and the species tree, and that it has an additional first column with random values. In my case, the formatted file is:

```text
NONE  Orthogroup  Aaeg  Aste  Cqui  Llon
NONE  OG0000000 93  0 5 9
NONE  OG0000001 81  0 5 0
NONE  OG0000002 33  21  25  1
NONE  OG0000003 10  5 8 0
NONE  OG0000004 0 0 5 90
NONE  OG0000005 0 0 58  1
NONE  OG0000006 26  0 16  9
NONE  OG0000007 1 0 4 91
NONE  OG0000008 0 0 0 48 
```

Tip to add a NONE column:

```bash
# Adding an extension after -i helps create a backup file automatically.
sed -i.old $'s/^/NONE\t/g' <INFILE> 
```

Tip to remove the last column of a file:

```bash
rev <INFILE> | cut -d$'\t' -f 2- | rev > <OG GENE COUNT CAFE READY> 
```

After converting your nexus file into Newick, we are ready to use CAFE. We can run the program inferring one or more lambdas. Before any attempt, it is common to estimate a general error model:

```bash
cafe5 -i <OG GENE COUNT> -t <NEWICK TIME TREE> -o Error_model -e
```

With:

- -i #input gene count tsv
- -t #time tree in Newick format
- -o #the name of the output folder. It is highly recommended to do so
- -e #will infer the error model

Then run the program specifying the error model inferred.

```bash
cafe5 -i <OG GENE COUNT> -t <NEWICK TIME TREE> -o CAFE_1Lambda -eBase_error_model.txt
```

with:

- -e<name_error_model> #important not to leave any space. As above, but here you specify the error model just inferred.

To compute multiple lambdas, you must tell CAFE how many different λs there are and which species or clades share them. The lambdas and their locations are specified in a tree file (specified with -y; it is a different tree file). An example tree file:

```text
(Llon:1,(Aste:1,(Cqui:2,Aaeg:2):1):1);
```

To run the 2 lambda analyses taking into consideration the error model:

```bash
cafe5 -i Orthogroups.GeneCount_CAFE.tsv -t TimeTree_CAFE.nwk -o 2L -y TimeTree_CAFE_2l.nwk -eError_model/Base_error_model.txt
```

For a detailed description of CAFE outputs, see the [manual](https://github.com/hahnlab/CAFE5). `*` indicates significant changes. Use grep to find significantly changed trees or gene families (orthogroups). These would be great candidates for further functional studies.

> N.B. It is also important to run multiple analyses with the same parameters to check for convergence of the inferred model. In fact, CAFE runs can sometimes hit a local minimum for -lnL instead of the global maximum, so they may not reflect the best birth-death modelisation. For this reason, multiple runs are mandatory, and you can compare them using lnL when results use the same parameters, or using BIC and AIC when comparing results with different parameters.

Once you have your set of genes of interest, you can perform [enrichment analyses](../09_GeneAnnotation_functional_enrichment/) using TopGO.

## Interpretation

- lambda: maximum-likelihood estimation of global or local gene family evolutionary rates. Since the tree used is a time tree, branch lengths are in millions of years; the value describes the turnover per gene per million years. With a reasonable evolution hypothesis, different species can be grouped into different lambdas.
- gamma: even if the same λ could describe all species, this does not mean that all gene families evolve at the same rate. Γ divides gene families into rate categories that share the same mean λ (based on how this parameter has been distributed). Reasonable values for gamma are between two and five.
- alpha (present only if gamma >= 2): defines the shape of the gamma distribution built around λ. Small α means that some gene families evolve very fast and others very slowly, while big α means the opposite.
- epsilon (present only if gamma >= 2): it represents the number of static families that do not show any turnover.
