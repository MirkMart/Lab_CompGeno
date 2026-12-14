# Species collection and dataset creation

To start a comparative genomics project, you need genomes to compare. Once species of interest have been identified (no more than 5-6 + _Anopheles stephensi_), you need to download their data.

## Download using NCBI datasets

Modern machines can support specific tools. One example is `dataset`, which is designed to work with NCBI datasets, the new NCBI repository for all the genomic, taxonomic, and genetic content of the center.

Using NCBI genome datasets, filter for species of interest (those already annotated), select the ones you want to use, and list their accession numbers in a file. After reading the written information carefully, NCBI provides the command we should run. It is similar to the following, which has been shortened to retrieve only the two files we need to continue our tutorial.

```bash
#|sequence|
datasets download genome accession <ACCESSION_NUMBER> --include gff3,genome
```

Since species we want are at least 4, I recommend you to use a for loop to iterate through many accession number, making the process easier and more direct. Otherwise, to make the process easier and faster, you can use the script [download_dataset](../../00_practice/99_scripts/download_dataset.sh).

You can find the script here: `/home/PERSONALE/mirko.martini3/Lab_CompGeno/00_practice/99_scripts/download_dataset.sh`

> Pay attention to the input file format required by the script.

## Direct download

A second, more "direct" approach is to use the FTP protocol and the `wget` command.

From the genome dataset page of a species, it is possible to reach the FTP site of the species itself, where you can double-check if annotation is present (a `*.faa` file should be present, but more specifically you are interested in `.gff`). Manually, from this FTP page you can copy the link to the file you need and use `wget` to retrieve it.

## Longest isoform and translation

In a genome, after annotation, it is not uncommon to have multiple isoforms of the same sequence (especially if you used a transcriptome to increase annotation precision). To avoid biasing your analyses, remove these isoforms using the program [AGAT](https://github.com/NBISweden/AGAT). AGAT uses several [Perl scripts](https://agat.readthedocs.io/en/latest/index.html). To keep the longest isoforms, you will use [agat_sp_keep_longest_isoform.pl](https://agat.readthedocs.io/en/latest/tools/agat_sp_keep_longest_isoform.html). Then, you will extract and translate sequences annotated as genes using [agat_sp_extract_sequences.pl](https://agat.readthedocs.io/en/latest/tools/agat_sp_extract_sequences.html).

```bash
agat_sp_keep_longest_isoform.pl --gff <GFF_file> -o <output_file>
agat_sp_extract_sequences.pl -g <GFF_longest_file> -f <FASTA_file> -t cds -p --cfs --output <output_file>
#N.B. AGAT use a particular module that wants the FASTA file to be wrapped. Here, it is important NOT to have single-line FASTA. If you already have, try to use the command 'fold'
```

Option description:

- --gff/-g #gff file name
- --output/-o #output file name
- -f #fasta file name
- -t #type of sequence to extract. In this case, CDS (coding sequences)
- -p #enable translation from nucleotide to amino acid
- --cfs #clean_final_stop deletes all * symbols that indicate a STOP codon at the end of the translated sequence (which is expected)

**Remember**: files are many. Use a for loop (or [a script](../../00_practice/99_scripts/AGAT_longest_extract.sh)...)

### Pseudogene deletion

Even though you cannot trust that everything was made by someone else or by a program, sometimes _trust is good, but control is better_. Annotation files can contain mistakes, and sequences labelled with the CDS tag can contain STOP codons. In this case, you are looking at a pseudogene, not a gene, and you must delete it from your proteome/genome since you are interested only in working coding sequences.

I designed the script [pseudogene_find_eliminate](../../00_practice/99_scripts/pseudogene_find_eliminate.sh) to do such work for you, deleting every sequence that contains a `*`. Remember to check the steps that are performed and, if needed, run it.

```bash
bash pseudogene_find_eliminate.sh
```

You can find the script here: `/home/PERSONALE/mirko.martini3/Lab_CompGeno/00_practice/99_scripts/pseudogene_find_eliminate.sh`

## Days of Future Past

Since you are already playing with a GFF file, also run the command

```bash
agat_sp_extract_sequences.pl -g {<GFF_longest_file>} -f {FASTA_file} -t cds --cfs -roo --output {output_file}
```

In this case, the `-p` option is absent, so nucleotide sequences are not translated into amino acids, but `-roo` (--remove_orf_offset) is present. This flag is indispensable because, without it, all proteins whose first codon is in a frame different from the first (encoded by AGAT with 0) will be extracted erroneously, with leading nucleotides that will subsequently shift the frame. With the `-p` flag, AGAT automatically takes into consideration the protein phase, but this is not true when `-t CDS` is performed alone.
