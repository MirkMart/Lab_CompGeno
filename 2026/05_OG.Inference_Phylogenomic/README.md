# Orthology inference

When setting up a phylogenetic/phylogenomic project, the first step is to identify **orthologous genes**. Even before, you need to create your personal dataset ([dataset_creation.md](./dataset_creation.md))

## Orthologs, Paralogs and Orthogroups

### What are orthologs and paralogs genes?

* Orthologs are commonly defined as pairs of genes that started diverging after **speciation** events.  
* Paralog genes, on the contrary, started diverging after **duplication** events.  

### Why are we interested in strictly orthologous genes in phylogenetic inference?

*"Phylogenies require orthologous, not paralogous genes"* [Walter M. Fitch](https://academic.oup.com/sysbio/article-abstract/19/2/99/1655771).  

By definition, since orthologs genes arise by speciation events, they share the same evolutionary history of the underlying species. Moreover, besides phylogenetics, orthologs genes should share the same **biological function**, while paralogous genes are believed to differ in function (‘ortholog conjecture’ [Nehrt et al., 2011](https://journals.plos.org/ploscompbiol/article?id=10.1371/journal.pcbi.1002073)).

However, as usual in biology, be aware of this latest corollary, recently ortholog conjecture has been largely questioned (see [Stamboulian et al., 2020](https://academic.oup.com/bioinformatics/article/36/Supplement_1/i219/5870499) and [Lynch and Conery, 2000](https://science.sciencemag.org/content/290/5494/1151.abstract?casa_token=xqdhpSn423QAAAAA:mi5ecKfOTYeHPuelYUEP0zBd7gM-fEVWJDjZktvNo-bfFX5XjY44ns7epbpUHi9DmqzPv7id9Km2jA), [Gout and Lynch, 2015](https://academic.oup.com/mbe/article/32/8/2141/2925587?login=true) for for some interesting hints on fate of duplicated genes )

**Just to make things more complex...**

### Classification of orthologs and paralogs

Orthology is **always** defined by phylogenetics and the unit of comparison:

1. **One-to-one orthologs:** in both species, there is only one copy of the gene; they arise after a speciation event (x1 and y1, x2 and y2).
2. **Many-to-one** and **one-to-many orthologs:** after a speciation event, one or more duplication events occurred in one of the two lineages; as a result, we have **three or more** ortholog genes (x1, y1, and z1)!
3. **Many-to-many orthologs:** after a speciation event, one or more duplication events occurred in both lineages; as a result, we have **multiple copies** of orthologous genes.
4. **Paralogs:** (x1 and x2, y1 and y2)
5. **In-paralogs:** are defined over a triplet. It involves a pair of genes and a reference speciation event. A gene pair is an in-paralog if the genes are paralogs and were duplicated after the reference speciation event (x1 and x2 with respect to S1).
6. **Out-paralogs:** is also a relation defined over a pair of genes and a reference speciation event. This pair is out-paralogs if the duplication event that relates them predates the speciation event of reference (x1 and x2 with respect to S2).

![Example](../99_Figures/Orthologs_Paralogs.png)

...and others (see chapter "Inferring Orthology and Paralogy" [Anisimova, 2019](https://core.ac.uk/download/pdf/289121767.pdf)).

### and Orthogroups?

An orthogroups is a group of orthologs genes descending from the **last common ancestor** (LCA) of a group of species. (*i.e.* extension of the concept of orthology to multiple species). An orthogroup is always defined by a reference speciation event!

**In phylogenomics, one of the most common things is to use only 1-to-1 orthologs** (Orthogroups with only one copy for each species)
**However, the study of gene families (paralogs + orthologs genes) evolutionary dynamics is getting more and more attention in recent years**

### How can we identify orthologs?

If we are setting up an experiment involving Sanger sequencing of a marker, we should know *a priori* that all fragments are orthologs to each other (choose the markers and primers based on knowledge from the literature). A common way is to use mtDNA sequences and nuclear ribosomal RNA (*e.g.* 28s).

If we are dealing with NGS data such as transcriptomes or WGA, we have a lot of nice software to choose from; one of the most popular is...

## [Orthofinder](https://github.com/davidemms/OrthoFinder) (no more than 15 minutes with 40 CPUs)

In brief, the OrthoFinder algorithm is subdivided into 4 major steps:

1. **Orthogroups inference** using *bidirectional best hit (BBH)*, construction of an orthogroup graph and clustering genes into discrete orthogroups.
2. **Inference and rooting** of **specie** tree.
3. **gene tree** inference and rooting for each orthogroup.
4. Inference of **orthologs and gene duplication events** reconciling rooted species and gene trees.

The detailed explanation of each step is not the aim of this course; however, if you are interested in orthology inference, you should look at the two Orthofinder papers ([Emms and Kelly, 2015](https://genomebiology.biomedcentral.com/articles/10.1186/s13059-015-0721-2?optIn=false) and [Emms and Kelly, 2019](https://genomebiology.biomedcentral.com/articles/10.1186/s13059-019-1832-y)). Just keep in mind the extreme importance of the* bidirectional best hit*; it is the only way to account for possible gene loss in one of the two lineages. (Think about what can happen in orthology inference if the blue human gene in figure 1A were lost...).

Besides these theoretical but important questions, one of the most valuable things about Orthofinder is its *usability*. A *quick-and-dirty* Orthofinder analysis can be simply run with:

```bash
orthofinder -f <proteoms_folder>
```

> Remember to remove isoforms from a proteome before performing OG inference
> Remember that it is always a good practice to rename (using e.g. `sed`) proteome headers; just be sure to keep a unique identifier. *e.g* `<SPECIE_NAME>|<PROTEIN/GENE_NAME>` or `<PROTEIN/GENE_NAME>|<SPECIE_NAME>`. In our pipeline, it is not required, since the Orthofinder run pastes the proteome name into the sequence header, doing it for us.

```bash
for prot in *.faa; do ID=$(basename -s .faa "$prot"); sed -i.old -E "s/>(rna-XM_[0-9]+\.[0-9]) (gene=gene-.[^ ]+) name=(.[^ ]+) .+$/>${ID}\|\3/" "$prot"; done
```

NB: In our case, having the species name clearly separated from the gene/protein name is **fundamental**!

Orthofinder will print a lot of useful outputs. Some of the most important (IMO) are: `Comparative_Genomics_Statistics/Statistics_Overall.tsv` and `Comparative_Genomics_Statistics/Statistics_PerSpecies.tsv`

Orthogroups can be found in:

* `Orthogroup_Sequences`
* `Single_Copy_Orthologue_Sequences`

We will use these latest files for a simple phylogenetic inference.

## Paralog filtering

After orthology inference, paralogs can interfere. Many programs address this problem. Two are [DISCO](https://github.com/JSdoubleL/DISCO/) and [PhyloPyPruner](https://pypi.org/project/phylopypruner/). Unlike Orthofinder, these two programs compute phylogenetic tree-based orthology inference. To make everything easier, we will use DISCO.

The DISCO script requires a specific header syntax to work properly. Luckily, the supported syntax is the one we already implemented and used so far (SPECIES|SEQUENCE_ID). The script wants gene trees as input. Before running it, install treeswift if it is not in `text_env`.

Before performing any filtering, check the header used to identify tips in the tree. You can see that they are not the ones you provided in your proteomes (`speciesname|proteinID`), but there is an extra ID, and now it is `speciesname_speciesname|proteinID`. You need to restore the original name you chose. Try to do it (for example, you can use sed and substitute every occurrence of species names followed by an underscore with nothing). Also, since you are already deleting useless parts of the tree, remove the node names!

```bash
pip install treeswift #it is a common command to install python modules
python3 disco.py -i <TREE> -o <OUTPUT> -d "|" -m <N_SPECIES_TO_MAINTAIN> --remove_in_paralogs --keep-labels --verbose > disco.log

# Actual command adapted for OrthoFinder v.3 output
while IFS=' ' read -r OG tree; do python3 /home/PERSONALE/mirko.martini3/Lab_CompGeno/00_practice/99_scripts/disco.py -i <(echo "$tree") -o ../../../01_DISCO/${OG/:/}.nwk -d "|" -m 4 --remove_in_paralogs --keep-labels --verbose >> ../../../01_DISCO/disco.log; done < <(sed -E 's/[A-Z][a-z]{5}_//g; s/\)n[0-9]*+/\)/g' Resolved_Gene_Trees.txt)
```

You can find the disco script here: `/home/PERSONALE/mirko.martini3/Lab_CompGeno/00_practice/99_scripts/disco.py`

with:

* -i #input tree file
* -o #output file name
* -d #delimiter between species name and sequence name
* -m #number of species that the polished tree, after paralogs pruning, should contain at least
* --remove_in_paralogs #Remove in-paralogs before rooting/scoring tree.
* --keep-labels #Keep original leaf labels instead of relabeling them with their species labels

This last option is particularly important since we are using DISCO a bit improperly. Maintaining labels is indispensable since we are working on trees, not orthogroups, so we have to rebuild them after pruning. To do this, we first have to split our DISCO outputs because a single gene tree can yield more than one subtree if it is large enough and informative. Then, you can recreate these orthogroups. Luckily, there is already a script that does both jobs [split_disco_output](/home/PERSONALE/mirko.martini3/Lab_CompGeno/00_practice/99_scripts/split_disco_output.sh). The only thing to do is to specify, as the first positional variable, the folder that contains all the OGs inferred by OrthoFinder. Before anything else, remember to delete those files that did not pass our filter and were not populated (N.B. try to do it yourself)

You can find the script `split_disco_output.sh` in `/home/PERSONALE/mirko.martini3/Lab_CompGeno/00_practice/99_scripts/split_disco_output.sh`

## Alignments and trimming

Our first step is to build a species tree where branch lengths are proportional to the mean amino acid change among species. We will work for this task with single-copy complete orthogroups, those that contain every species and only one sequence for each of them.

Now we can perform single-gene alignments using [MAFFT](https://mafft.cbrc.jp/alignment/server/) in AUTO mode.

```bash
mafft --auto --anysymbol <FASTA_FILE> > <OUTPUT_FILE>
```

**SUGGESTION:** Since you will likely have hundreds of genes, try to use a `for` loop.

When working with alignments, it is often a good idea to remove gappy positions and/or unalignable regions. This step can improve species-tree inference and speed up analyses. For this task, we are using [BMGE](https://gitlab.pasteur.fr/GIPhy/BMGE).

BMGE is a sequence trimmer that improves the quality of multiple sequence alignments by identifying and removing poorly aligned regions using an entropy-based approach. Another important parameter is `-g`, which specifies how to treat gap positions (vertically, positions with more than <row_rate>% absence are eliminated).

```bash
bmge -i <input_alignment> -t AA -m BLOSUM62 -e 0.5 -g <gap> -of <OUTPUT_FILE> -oh <OUTPUT_HTML>
```

With:

* -jar #identify the program executable file
* -i #input alignment files
* -t #sequence type. In this case, AA
* -m #matrix. When compared species are dissimilar. Here, I suggest using BLOSUM30
* -e #maximum entropy value
* -g #<row_rate>: real numbers corresponding to the maximum gap rates allowed per character
* -of #output in FASTA format. Also defines the output name
* -oh #output in HTML format. Days of a future past: these outputs will be understood later

**SUGGESTION:** Since we will likely have hundreds of genes, try to use a `for` loop.

To perform a species-tree inference following a supermatrix approach, we need to concatenate our single-gene alignments. Before doing so, modify the header of the trimmed, aligned OGs to keep only the species name. This step is necessary to concatenate all genes into a single supermatrix.

```text
>SPECIE_NAME
```

```bash
AMAS.py concat -y nexus -i <SINGLE_GENE_ALIGMENTS> -f fasta -d aa -t <name_output>
```

Where:

* concat #enables the concatenator function of AMAS
* -y #specify the output format
* -i #input files. They all need to be listed
* -f #format of the input files
* -d #type of sequence (amino acid)

You can find AMAS here: `/home/PERSONALE/mirko.martini3/Lab_CompGeno/00_practice/99_scripts/AMAS.py`.

Once we have concatenated the alignments, we can directly run a phylogenetic analysis using the so-called "super-matrix" and the partition file if we want to perform a partition-based analysis (usually recommended; see [advanced iqtree tutorial](http://www.iqtree.org/doc/Advanced-Tutorial) for a tutorial). For an unpartitioned analysis, we only need the command:

```bash
iqtree -m TESTNEW -b 100 -s <TRIMMED ALN> --prefix <PREFIX> -nt AUTO
```

Congrats, you have a species tree on which to perform gene family evolutionary analyses! Keep in mind that you can try to perform more sophisticated analyses using partition models!
