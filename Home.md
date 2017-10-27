# Illumintaing the dark side of the metagenomes with MMseqs2

Here we are going to do is to use the MAGs from Delmont et al. 2107 to try to identify those **environmental unknowns** (eupc) that are present in the population genomes and can be classified as **population genomic unknowns** (pugc) and be candidates to become a **genomic unknown**. For this we will need:
- [MMseqs2](https://github.com/soedinglab/mmseqs2): We will use the cluster and search modules. MMseqs2 wiki is full of information, have a look!
- [Delmont et al. 2017 ORFs](http://metagenomics.eu/files/TARA_non_redundant_MAGs_AA.fa.gz): We will use the ORFs identified in the population genomes in [Delmont et al. 2017](http://merenlab.org/2017/05/21/thousand-genomes-from-tara/) as query for our search
- [UNKNOWN database](http://metagenomics.eu/files/eupc_gupc.fasta.gz): A collection of protein clusters with unknown clusters
- [TARA MAGs contextual data](http://metagenomics.eu/files/TARA_MAGs_v3_metadata.txt): The contextual data associated to each MAG
- [TARA MAGs orf2mag](http://metagenomics.eu/files/orf2mag.tsv.gz): The mapping to associate each orf to it's MAG

## Create the working folder

First we will create a folder for each group where we will work:

```bash
GROUP=group1
WD=~/Projects/unknowns_"${GROUP}"
mkdir -p "${WD}"
cd "${WD}"
```
> Change group1 to your group

## Download the data
We will download the database with unknowns and the ORFs from the MAGs.
```bash
wget http://metagenomics.eu/files/TARA_MAGs_v3_metadata.txt
wget http://metagenomics.eu/files/orf2mag.tsv.gz
wget http://metagenomics.eu/files/eupc_gupc.fasta.gz
wget http://metagenomics.eu/files/TARA_non_redundant_MAGs_AA.fa.gz
wget http://metagenomics.eu/files/TARA_non_redundant_MAGs_AA.fa.gz
```

## Create a MMseqs2 database
As many other programs that perform sequence searches we will need to create a special format DB from our database of unknowns. In addition, MMseqs2 also needs a DB for our queries. MMseqs2 has the **createdb** for this purpose, these DBs can be used for clustering and searching. Let's do it:
```bash
mmseqs createdb eupc_gupc.fasta.gz EUGUdb 
mmseqs createdb TARA_non_redundant_MAGs_AA.fa.gz MAGdb
```

## Clustering our MAG database
The database from the MAGs contains 2,288,202 ORFs, we will cluster it to reduce the computational time of our searches with **cluster**. First we need to create a temporary folder (is recommended to be created in a local drive):
```bash
mkdir tmp
```
Let's cluster our reads at 50%:
> We will skip this part and use a faster but less sensitive method

```bash
mmseqs cluster MAGdb MAGdb_clu tmp --threads 8 --min-seq-id 0.5
```

MMseqs2 also includes the [**linclust**](https://www.biorxiv.org/content/early/2017/05/25/104034) mode that clusters almost in linear time down to 50% of identity. From the publication:
>A crucial insight to achieve linear time complexity is that we need not align every sequence with every other sequence sharing a kmer. We reach similar sensitivities using a star alignment strategy in which for each group of sequences sharing a k-55 mer (dotted boxes in 1b) only a single "centre" sequence is compared to all others in the group.

```bash
mmseqs linclust MAGdb MAGdb_clu tmp --threads 8 --min-seq-id 0.5
```


MMseqs2 will create a DB with the cluster representatives, we can get all the information that with need with the following commands. First we will get a tsv file with the clustering results:

```bash
mmseqs createtsv MAGdb MAGdb MAGdb_clu MAGdb_clu.tsv
```

We can convert this long tsv to a wide one:
```bash
awk 'NF>1{a[$1] = a[$1]"\t"$2};END{for(i in a)print i"\t"a[i]}' MAGdb_clu.tsv > MAGdb_clu_wide.tsv
```

Or we can get the representative sequences:
```bash
    mmseqs createseqfiledb MAGdb MAGdb_clu MAGdb_clu_seq
    mmseqs result2flat MAGdb MAGdb MAGdb_clu_seq MAGdb_clu_seq.fasta
```
The output format of MAGdb_clu_seq.fasta is not a *traditional* fasta, it contains a line with just the identifier:
```
>1736
>1736
MYILKLIFTSFIIIFFANSANAEVDKEVAYIFNSFSFLVHGFLVMLMAAGFCMLETGLVRAKNAVVQCAKNIGLYSIAGLMFAFVGYNLMYDGVVENTGWIGSFNIWSPSDVSLDDGYSAGSDWFFQMVFCATAASIVSGAVAERVKLSSFLIFVVVLTGFIYPIQGSWSWGTGFLAGAGFLDFAGSSIVHGVGGWAALTGCLILGARKGKYADDGSVKPMPGSNLPLATLGTFLLWFGWFGFNGGSQLAMGSAADVNAISNIYINTNLAAAGGVVVAILMTMIYYKKTDLTMALNGALGGLVAITAEPLMPSPILAIFIGAVGGFIVVMTIPLLDKLKIDDVVGAIPVHLFAGIWGTIAVVFSNSDANFGAQIYGIFAIGIFTIIASGVAWYIIKMIMGIRVTPEQELEGVDVSEIGMEAYPDFRK
```

We will use some awk magic to clean the file:
```bash
awk 'NR%3!=1' MAGdb_clu_seq.fasta > MAGdb_clu_rep.fasta
```

## Identifying environmental unknown protein clusters in the MAGs
We will try to identify environmental unknown protein clusters in our MAGs, this way we will have potential candiates to become genomic unknowns. Until further confirmation, they will be considered population genomic unknowns.

We will use **search** to compare our MAG representative sequences against the database of unknowns. First a little bit of cleaning:
```bash
rm -rf tmp/*
```

Let's create a DB with our clustered fasta file:

```bash
mmseqs createdb MAGdb_clu_rep.fasta MAGdb_50_rep
```

And create an index for the target DB to speed up the process:
```bash
mmseqs createindex EUGUdb
```

Let's search:
```bash
mmseqs search MAGdb_50_rep EUGUdb resultDB tmp --threads 8 -s 1
```

> We are using -s 1 to do a fast search, in a real experiment increase -s

Now let's get the results:
```bash
mmseqs convertalis MAGdb_50_rep EUGUdb resultDB resultDB.m8
```

Let's repeat the search but this time using a coverage filter of 80%:
```bash
rm -rf tmp/*
mmseqs search MAGdb_50_rep EUGUdb resultDB80 tmp --threads 8 -s 1 -c 0.8
mmseqs convertalis MAGdb_50_rep EUGUdb resultDB80 resultDB80.m8
```

Let's get the top hits with awk:
```bash
awk '!a[$1]++' resultDB80.m8 > resultDB80_tophits.m8
```

Let's check if we manage to annotate some of the environmental unknowns:
```bash
grep -c 'eupc' resultDB80_tophits.m8
```

Yay! MAGs are super useful!

