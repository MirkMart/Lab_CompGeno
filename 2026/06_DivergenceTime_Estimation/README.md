# Divergence Time Estimation (1h40m with 6 CPUs)

## Estimate divergence time in a Maximum Likelihood framework

Traditionally, divergence time estimation was performed through **Bayesian analyses** (*e.g* Beast), and this is still the common and preferred practice when analyzing a few to a moderate number of loci. However, the large amount of data available from NGS projects has made the use of maximum-likelihood-based software more common, especially when divergence time estimation is not the main goal of the research (in which case Beast is still more widely used). Bayesian analyses can naturally account for and display many different sources of uncertainty, from model selection (actually, it is not model selection but  **model averaging**) to topology and, obviously, divergence time. Moreover, Bayesian inference has the great advantage (but also disadvantage) of being able to incorporate a prior in the form of probability distributions. However, it is also a double-edged sword, since this type of analysis requires a long computational time.

As previously said, ML can overcome this issue and, as with almost everything, we can carry on these analyses again with IQ-TREE! It implements the least-squares dating (LSD2) method to build a time tree when you have date information for tips or ancestral nodes ([here](https://academic.oup.com/sysbio/article/65/1/82/2461506) the link for the original paper).

These are the main functions provided by IQ-TREE:

![time tree reconstruction](../99_Figures/LSD.png)

**Tip dating** is commonly used in two different scenarios:

1. When analyzing viruses
2. When you have a tree built up including extinct taxa.

**Ancestral dates** are used when you have fossil data and want to constrain, usually between two boundaries, the age of a/multiple specific node/s.

In this tutorial, we will focus only on this latest method. Moreover, because this course is not focused on divergence time estimation and we only need an ultrametric tree for gene family evolutionary analyses, we will use previously estimated divergence times to calibrate our tree. In my case, I relied on the [time tree](https://timetree.org/) database.

The only file we need to prepare is a date file in which we specify the calibration point. It should look something like:

```text
taxon1,taxon2 -50
taxon3,taxon4,taxon5 -100
```

For example, this means the most recent common ancestor (MRCA) of taxon1 and taxon2 was 50 mya (million years ago), and the MRCA of taxon3, taxon4, and taxon5 was 100 mya. Note that **no space** should be added to the comma-separated list of taxa, as a space is used as a separator between the taxon list and dates.

Now we are ready to estimate divergence times.

```bash
iqtree -s <CONCATENATED ALIGNMENT> --date <CALIBRATION FILE> --date-tip 0 -o <OUTGROUP> -m TESTNEW -nt 6 --prefix time_tree --date-options "-u 1" 
```

with:

- --date-tip 0 #disables tip dating
- --date #enable fossil calibration dating
- --date-options "-u 1 -k" # `-u 1` restrains the minimum branch length to 1. `-k` confirms the use of fossil calibration

**NB:** This command will re-estimate a species tree with an unpartitioned model; you should add the flags ```-te <SPECIES TREE>``` and ```-spp BEST-FITTING PARTITIONING SCHEME>``` if you want to re-use a previously estimated species tree and best-fit partitioning scheme.
