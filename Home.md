# Classifying gene differences in A.thaliana and A.lyrata using MCScan and linux text processing
Requested by Dr. Won Yim.
`Won Yim Lab.` [Plant Genomics Lab](https://www.plantbioinformatics.org/)
## Purpose
info
Synteny between *Arabidopsis thaliana* and *Arabidopsis lyrata* were analyzed using the protocol from a Github repository: https://github.com/tanghaibao/jcvi/wiki/MCscan-(Python-version). Both species will be compared against each other with reference chromosome being *A.thaliana* and *A.lyrata*. This will be used to determine the ortholog and tandem counts between the two to help solve the difference in why *A.thaliana* has ~5000 exon/intron lower gene count compared to *A.lyrata*.


## Important Notes
warning
Installation procedures, [file type explanations](https://hackmd.io/IyT4TYMcSB-CsMZMG1Njig?both#File-explanation), [citations](https://hackmd.io/IyT4TYMcSB-CsMZMG1Njig?both#Citations) found towards the end of this markdown.


## Importing Files from the Internet
info
Downloadable files from the internet can be used using the following:
```bash
$ wget <URL link>
```
However, some links require login information. If using a browser, simply download the file and know the location of that file. Files from an operating system, such as windows, can be transferred to a virtual machine using the following command:
```bash
$ cp <copy file, file location> <paste in file location>
```


**Execute**
info
The following files were downloaded from [phytozome](https://phytozome.jgi.doe.gov/pz/portal.html):`Athaliana_447_Araport11.annotation_info.txt` 
`Athaliana_447_Araport11.cds_primaryTranscriptOnly.fa.gz`
`Athaliana_447_Araport11.gene.gff3.gz`
`Alyrata_384_v2.1.annotation_info.txt`
`Alyrata_384_v2.1.cds_primaryTranscriptOnly.fa.gz`
`Alyrata_384_v2.1.gene.gff3.gz`, 
and copied into the Ubuntu 16.04 LTS virtual machine.

```bash
$ cp /mnt/c/Users/rsilv/{Athaliana_447_Araport11.annotation_info.txt,Athaliana_447_Araport11.cds_primaryTranscriptOnly.fa.gz,Athaliana_447_Araport11.gene.gff3.gz,Alyrata_384_v2.1.annotation_info.txt,Alyrata_384_v2.1.cds_primaryTranscriptOnly.fa.gz,Alyrata_384_v2.1.gene.gff3.gz} ./
```

info
`gzip -d` can be used to remove the zipped or `.gz` extension.
```bash
$ gzip -d <files>
```

**Execute**
info
This unzips all files within the folder.

```bash
$ gzip -d *
```
info
List information of file within the current directory.

```bash
$ ls
```
success
```file
Alyrata_384_v2.1.annotation_info.txt           Alyrata_384_v2.1.gene.gff3                   Athaliana_447_Araport11.cds_primaryTranscriptOnly.fa
Alyrata_384_v2.1.cds_primaryTranscriptOnly.fa  Athaliana_447_Araport11.annotation_info.txt  Athaliana_447_Araport11.gene.gff3
```


## Removing Alternative Splicing in FASTA and GFF3 Files
info
The following process parses and formats the `fa` and `gff` files into readable input for the `jcvi` program.


### Removing Alternative Splicing in FASTA file
info
Below comment will remove alternative splicing ID such as ".1".
```
$ awk -F "." '{print $1}' <fasta> > <output_rename>
```

info
To check first 10 lines of file, we can use head
```bash
$ head <fasta>
```
```bash
$ head -n <number of line; default is 10> <file_name>
```
or you can use `less` or `cat` or others
```bash
$ less <file_name>
```
```bash
$ cat <file_name>
```

**Input**
info
The command:
```bash
$ head -n 2 Alyrata_384_v2.1.cds_primaryTranscriptOnly.fa Athaliana_447_Araport11.cds_primaryTranscriptOnly.fa
```
outputs the inside of the file:
```
==> Alyrata_384_v2.1.cds_primaryTranscriptOnly.fa <==
>AL706U10010.t1 pacid=35918146 polypeptide=AL706U10010.t1 locus=AL706U10010 ID=AL706U10010.t1.v2.1 annot-version=v2.1
ATGGTCTCCGTTAGATCATTTCTGGGCACTGCTTCGATAGAATCGTCCGCCATTTCTAGGGTTCTTAATAGGGATTTGAT

==> Athaliana_447_Araport11.cds_primaryTranscriptOnly.fa <==
>ATCG00500.1 pacid=37375748 polypeptide=ATCG00500.1 locus=ATCG00500 ID=ATCG00500.1.Araport11.447 annot-version=Araport11
ATGGAAAAATCGTGGTTCAATTTTATGTTTTCTAAGGGAGAATTGGAATACAGAGGTGAGCTAAGTAAAGCAATGGATAG
```

**Execute**
```bash
$ awk -F "." '{print $1}' Athaliana_447_Araport11.cds_primaryTranscriptOnly.fa > ATH.cds
$ awk -F "." '{print $1}' Alyrata_384_v2.1.cds_primaryTranscriptOnly.fa > ALY.cds
```
```bash
$ head -n 2 ATH.cds
$ head -n 2 ALY.cds
```
info
The first 2 lines of the output is shown below:

	success
**Output**
```bash
>ATCG00500
ATGGAAAAATCGTGGTTCAATTTTATGTTTTCTAAGGGAGAATTGGAATACAGAGGTGAGCTAAGTAAAGCAATGGATAG

>AL706U10010
ATGGTCTCCGTTAGATCATTTCTGGGCACTGCTTCGATAGAATCGTCCGCCATTTCTAGGGTTCTTAATAGGGATTTGAT
```

### GFF to BED Conversion and Removing Alt. Splicing
#### GFF to BED
info
The python program will use formats and gff modules under JCVI packge. It will read gff3 file and convert to bed format. This will take only mRNA from GFF3 file and save mRNA coordinate information with Name as key.
```example
python -m jcvi.formats.gff bed --type=<type of gff feature> --key=<key value of gff file> <input gfffile> -o <output file name>
```
The python program takes in data from the    `gff3` file and then outputs the data into a    `bed` file format. The `python -m` command calls python to run `jcvi.formats.gff`, and calls the `bed` option. `jcvi` is a utility library which contain analyze tools for bioinformatics. The next module, `formats`, which format into "bioinformatic file formats". The next script, `gff`, takes in any `gff` files as input and outputs it into a certain file format: `bed`.

The option `--type=mRNA` extracts the `type`: `mRNA`, from the gff3 file. `--key=Name` specifies `Name` as the attribute to extract from the 9th column of the `gff3` file. The `-o` option outputs the result in a file (ex: `ATH.bed`). The process is done for `Alyrata_384_v2.1.gene.gff3`. The head of the following output looks like this:

**Input**
info
The command:
```bash
$ head -n 5 Alyrata_384_v2.1.cds_primaryTranscriptOnly.fa Athaliana_447_Araport11.cds_primaryTranscriptOnly.fa
```
outputs the inside of the file:
```
==> Alyrata_384_v2.1.gene.gff3 <==
##gff-version 3
##annot-version v2.1
##species Arabidopsis lyrata
scaffold_1      phytozomev11    gene    2       2541    .       -       .       ID=AL1G10010.v2.1;Name=AL1G10010;ancestorIdentifier=918720.v1

==> Athaliana_447_Araport11.gene.gff3 <==
##gff-version 3
##annot-version Araport11
##species Arabidopsis thaliana
Chr1    phytozomev12    gene    3631    5899    .       +       .       ID=AT1G01010.Araport11.447;Name=AT1G01010
```

**Execute**
```bash
$ python -m jcvi.formats.gff bed --type=mRNA --key=Name Athaliana_447_Araport11.gene.gff3 -o ATH.bed
$ python -m jcvi.formats.gff bed --type=mRNA --key=Name Alyrata_384_v2.1.gene.gff3 -o ALY.bed
```
```bash
$ head -n 1 ATH.bed ALY.bed
```
success	
**Output**
```
==> ATH.bed <==
Chr1    3630    5899    AT1G01010.1       0       +

==> ALY.bed <==
scaffold_1      1       2541    AL1G10010.t1       0       -
```

#### Removing BED Alt. Splicing
info
The command below takes out alternative splicing in bed files.
```bash
$ sed -i 's/\.[0-9]//g' <bed_file>
$ sed -i 's/\.t[0-9]//g' <bed_file>
```
A script that substitutes(`s`) anything that contains a `.` and any number `[0-9]`, specified with a delimiter `\`, with a blank. The `g` makes it so that sed processes every occurence it happens within the file. The `-i` overwrites the file that its processing. `ATH.bed` takes the following form:

**Execute**
```bash
$ sed -i 's/\.[0-9]//g' ATH.bed
$ sed -i 's/\.t[0-9]//g' ALY.bed
```
```bash
$ head -n 1 ATH.bed ALY.bed
```
success
**Output**
```
==> ATH.bed <==
Chr1    3630    5899    AT1G01010       0       +

==> ALY.bed <==
scaffold_1      1       2541    AL1G10010       0       -
```


## Pairwise Synteny Search
### Comparing Two Species
info
The command below finds synteny between two species.
```bash
$ python -m jcvi.compara.catalog ortholog <specie_a(.bed + .cds)> <specie_b(.bed + .cds)>
```
Takes the input of two species. The module, `compara` is for "comparative genomics analysis". The script, `catalog`, is used to find the action `ortholog` which finds orthologs between two species. A pipeline is used which runs LAST. LAST includes scripts that scans and compares genomics data. More documentation and information of how it works is [here](http://last.cbrc.jp/). 

**Execute**
```bash
$ python -m jcvi.compara.catalog ortholog ATH ALY
```

### Output
success
**Output Log**
```log
18:03:14 [base] lastdb ALY ALY.cds
18:03:24 [base] lastal -u 0 -P 16 -i3G -f BlastTab ALY ATH.cds >ATH.ALY.last
18:03:40 [synteny] Assuming --qbed=ATH.bed --sbed=ALY.bed
18:03:40 [base] Load file `ATH.bed`
18:03:40 [base] Load file `ALY.bed`
18:03:40 [blastfilter] Load BLAST file `ATH.ALY.last` (total 474379 lines)
18:03:40 [base] Load file `ATH.ALY.last`
18:03:43 [blastfilter] running the cscore filter (cscore>=0.70) ..
18:03:44 [blastfilter] after filter (330107->30204) ..
18:03:44 [blastfilter] running the local dups filter (tandem_Nmax=10) ..
18:03:44 [blastfilter] after filter (30204->26424) ..
18:03:44 [synteny] Assuming --qbed=ATH.bed --sbed=ALY.bed
18:03:44 [base] Load file `ATH.bed`
18:03:44 [base] Load file `ALY.bed`
18:03:45 [base] Load file `ATH.ALY.last.filtered`
18:03:45 [synteny] A total of 26424 BLAST imported from `ATH.ALY.last.filtered`.
18:03:45 [synteny] Chaining distance = 20
18:03:46 [base] Load file `ATH.ALY.anchors`
A total of 22580 (NR:22391) anchors found in 125 clusters.
Stats: Min=4 Max=2148 N=125 Mean=180.64 SD=420.002864752 Median=23.0 Sum=22580
NR stats: Min=4 Max=2141 N=125 Mean=179.128 SD=417.73321584 Median=23.0 Sum=22391
18:03:46 [base] Load file `ATH.bed`
18:03:46 [base] Load file `ALY.bed`
18:03:46 [base] Load file `ATH.ALY.last`
18:03:49 [synteny] A total of 330107 BLAST imported from `ATH.ALY.last`.
18:03:50 [base] Load file `ATH.ALY.anchors`
18:03:50 [synteny] A total of 22580 anchors imported.
18:03:50 [synteny] 14420 new pairs found.
18:03:50 [synteny] Removed 3 existing anchors.
18:03:50 [synteny] Corrected scores for 719 anchors.
18:03:50 [synteny] Anchors written to `ATH.ALY.lifted.anchors`.
18:03:50 [base] Load file `ATH.ALY.lifted.anchors`
A total of 36997 (NR:24888) anchors found in 125 clusters.
Stats: Min=4 Max=3156 N=125 Mean=295.976 SD=664.485996409 Median=41.0 Sum=36997
NR stats: Min=4 Max=2325 N=125 Mean=199.104 SD=454.505019977 Median=24.0 Sum=24888
```

info
The python program produces the following files, displayed after using the `ls` command:


```bash
$ ls
```
success
**Files Outputted**
```
ALY.bck  ALY.cds  ALY.prj  ALY.ssp  ALY.tis          ATH.ALY.last           ATH.ALY.lifted.anchors  ATH.bed  bckp
ALY.bed  ALY.des  ALY.sds  ALY.suf  ATH.ALY.anchors  ATH.ALY.last.filtered  ATH.ALY.pdf             ATH.cds
```

info
Some files were omitted because they were unreadable using `head`. The files of interest are discussed here.

```bash
$ head -n 17 ATH.ALY.last 
```
success
```
# LAST version 921
#
# a=7 b=1 A=7 B=1 e=29 d=20 x=28 y=9 z=28 D=1e+06 E=13927.7
# R=10 u=0 s=2 S=0 M=0 T=0 m=10 l=1 n=10 k=1 w=1000 t=0.910239 j=3 Q=0
# ALY
# Reference sequences=31073 normal letters=35899637
# lambda=1.09602 K=0.335388
#
#    A  C  G  T
# A  1 -1 -1 -1
# C -1  1 -1 -1
# G -1 -1  1 -1
# T -1 -1 -1  1
#
# Fields: query id, subject id, % identity, alignment length, mismatches, gap opens, q. start, q. end, s. start, s. end, evalue, bit score
# batch 0
ATCG00500       AL2G21530       97.48   1467    25      1       1       1467    1       1455    0       2.19e+03
```



```bash
$ head -n 17 ATH.ALY.last.filtered 
```
success
```
AT1G67120       AL2G25500       95.80   16212   636     5       1       16203   1       16176   0       2.34e+04
```

```bash
$ head -n 1 ATH.ALY.last 
```
success
```
AT1G67120       AL2G25500       95.80   16212   636     5       1       16203   1       16176   0       2.34e+04
```

```bash
$ head -n 2 ATH.ALY.anchors 
```
success
```
###
AT1G54310       AL1G64530       1950
```

```bash
$ head -n 2 ATH.ALY.lifted.anchors
```
success
```
###
AT1G54310       AL1G64530       1950
```

**Visualization ATH.ALY.pdf**
![](https://i.imgur.com/lepdVoM.jpg)
info
The outputs are explained in the [File Explanation](https://hackmd.io/IyT4TYMcSB-CsMZMG1Njig?both#File-explanation) section.


## Pairwies Synteny Search (--full Option)
### ATH ALY Process
info
The `--full` option uses synteny blocks that have a 1 to 1 threshold. "Extra" orthologs will then be transferred into a Reciprocal Best Match (RBH) file.
```
$ python -m jcvi.compara.catalog ortholog --full <species_a> <species_b>
```


#### Execute
```bash
$ python -m jcvi.compara.catalog ortholog --full ATH ALY
```

#### Output
success
**Output Log**
```log
07:51:39 [base] lastdb ALY ALY.cds
07:51:49 [base] lastal -u 0 -P 16 -i3G -f BlastTab ALY ATH.cds >ATH.ALY.last
07:52:06 [synteny] Assuming --qbed=ATH.bed --sbed=ALY.bed
07:52:06 [base] Load file `ATH.bed`
07:52:07 [base] Load file `ALY.bed`
07:52:07 [blastfilter] Load BLAST file `ATH.ALY.last` (total 474379 lines)
07:52:07 [base] Load file `ATH.ALY.last`
07:52:10 [blastfilter] running the cscore filter (cscore>=0.70) ..
07:52:10 [blastfilter] after filter (330107->30204) ..
07:52:10 [blastfilter] running the local dups filter (tandem_Nmax=10) ..
07:52:10 [blastfilter] after filter (30204->26424) ..
07:52:11 [synteny] Assuming --qbed=ATH.bed --sbed=ALY.bed
07:52:11 [base] Load file `ATH.bed`
07:52:11 [base] Load file `ALY.bed`
07:52:11 [base] Load file `ATH.ALY.last.filtered`
07:52:12 [synteny] A total of 26424 BLAST imported from `ATH.ALY.last.filtered`.
07:52:12 [synteny] Chaining distance = 20
07:52:12 [base] Load file `ATH.ALY.anchors`
A total of 22580 (NR:22391) anchors found in 125 clusters.
Stats: Min=4 Max=2148 N=125 Mean=180.64 SD=420.002864752 Median=23.0 Sum=22580
NR stats: Min=4 Max=2141 N=125 Mean=179.128 SD=417.73321584 Median=23.0 Sum=22391
07:52:12 [synteny] Assuming --qbed=ATH.bed --sbed=ALY.bed
07:52:12 [base] Load file `ATH.bed`
07:52:13 [base] Load file `ALY.bed`
07:52:13 [base] Load file `ATH.ALY.anchors`
number of variables (125), number of constraints (100)
07:52:13 [base] `/home/hemzy/School/mcscan/athaly/test/work` not found. Creating new.
07:52:13 [lpsolve] write MIP instance to `/home/hemzy/School/mcscan/athaly/test/work/data.lp`
07:52:13 [base] scip -f /home/hemzy/School/mcscan/athaly/test/work/data.lp -l /home/hemzy/School/mcscan/athaly/test/work/data.lp.out >/dev/null
/bin/bash: scip: command not found
07:52:13 [lpsolve] You need to install program `scip` [http://scip.zib.de/]
SCIP fails... trying GLPK
07:52:13 [lpsolve] write MIP instance to `/home/hemzy/School/mcscan/athaly/test/work/data.lp`
07:52:13 [base] glpsol --cuts --fpump --lp /home/hemzy/School/mcscan/athaly/test/work/data.lp -o /home/hemzy/School/mcscan/athaly/test/work/data.lp.out -w /home/hemzy/School/mcscan/athaly/test/work/data.lp.list >/dev/null
/bin/bash: glpsol: command not found
07:52:13 [lpsolve] You need to install program `glpsol` [http://www.gnu.org/software/glpk/]
07:52:13 [quota] Selected 0 blocks.
07:52:13 [quota] Screened blocks ids written to `ATH.ALY.1x1`.
07:52:13 [base] Load file `ATH.ALY.anchors`
07:52:13 [base] Load file `ATH.ALY.1x1`
07:52:13 [base] Load file `ATH.bed`
07:52:14 [base] Load file `ALY.bed`
07:52:14 [synteny] Before: 125 blocks, After: 125 blocks
07:52:14 [synteny] Assuming --qbed=ATH.bed --sbed=ALY.bed
07:52:14 [base] Load file `ATH.bed`
07:52:15 [base] Load file `ALY.bed`
07:52:15 [base] Load file `ATH.ALY.last`
07:52:18 [synteny] A total of 330107 BLAST imported from `ATH.ALY.last`.
07:52:18 [base] Load file `ATH.ALY.1x1.anchors`
07:52:18 [synteny] A total of 22580 anchors imported.
07:52:19 [synteny] 16176 new pairs found.
07:52:19 [synteny] Removed 3 existing anchors.
07:52:19 [synteny] Corrected scores for 719 anchors.
07:52:19 [synteny] Anchors written to `ATH.ALY.1x1.lifted.anchors`.
07:52:19 [base] Load file `ATH.ALY.1x1.lifted.anchors`
A total of 38753 (NR:25062) anchors found in 125 clusters.
Stats: Min=5 Max=3437 N=125 Mean=310.024 SD=695.863509191 Median=41.0 Sum=38753
NR stats: Min=4 Max=2331 N=125 Mean=200.496 SD=454.971500189 Median=26.0 Sum=25062
07:52:19 [base] Load file `ATH.bed`
07:52:20 [base] Load file `ATH.ALY.1x1.lifted.anchors`
Chain started: 125 blocks
Chain 0: score=24281 59 blocks remained..
07:52:20 [synteny] MCscan blocks written to `ATH.ALY.1x1.blocks`.
07:52:20 [base] Load file `ALY.bed`
07:52:21 [base] Load file `ATH.ALY.1x1.lifted.anchors`
Chain started: 125 blocks
Chain 0: score=24809 49 blocks remained..
07:52:21 [synteny] MCscan blocks written to `ALY.ATH.1x1.blocks`.
07:52:21 [base] Load file `ATH.ALY.last`
07:52:21 [blast] Register best scores ..
07:52:23 [base] Load file `ATH.ALY.last`
07:52:25 [base] Load file `ATH.ALY.rbh`
07:52:25 [base] Imported 22772 records from `ATH.ALY.rbh`.
07:52:25 [base] Load file `ATH.ALY.rbh`
07:52:25 [base] Imported 22849 records from `ATH.ALY.rbh`.
07:52:25 [catalog] Recruited 1209 pairs from RBH.
07:52:25 [base] Load file `ATH.ALY.rbh`
07:52:25 [base] Imported 22772 records from `ATH.ALY.rbh`.
07:52:25 [base] Load file `ATH.ALY.rbh`
07:52:25 [base] Imported 22849 records from `ATH.ALY.rbh`.
07:52:25 [catalog] Recruited 919 pairs from RBH.
```

info
The output files are similar to the previous [process's](https://hackmd.io/IyT4TYMcSB-CsMZMG1Njig?both#Pairwise-Synteny-Search0) output. Redundant files are ommitted. Files shown below are different compared to the file output from the previous [process](https://hackmd.io/IyT4TYMcSB-CsMZMG1Njig?both#Pairwise-Synteny-Search0).

The new files will be compared to similar old files using the `diff` and `wc -l` command. `diff` will print lines that are unique between files. `wc -l` prints the number of lines found in a file. The `|` pipes the output.
```
diff <file_a> <file_b>
wc -l <file_a> <file_b>
'|'
```


success
**Files outputted**
```file
ALY.ATH.1x1.blocks
ALY.ATH.ortholog
ATH.ALY.1x1
ATH.ALY.1x1.anchors
ATH.ALY.1x1.blocks
ATH.ALY.1x1.lifted.anchors
ATH.ALY.ortholog
ATH.ALY.rbh
```


**Inspect**
```bash
$ head -n 2 ALY.ATH.1x1.blocks ALY.ATH.ortholog ATH.ALY.1x1 ATH.ALY.1x1.anchors ATH.ALY.1x1.blocks ATH.ALY.1x1.lifted.anchors ATH.ALY.ortholog ATH.ALY.rbh
```

success
**Output**

```file
==> ALY.ATH.1x1.blocks <==
AL1G10010       AT1G02205
AL1G10020       AT1G02190

==> ALY.ATH.ortholog <==
AL1G10010       AT1G02205
AL1G10020       AT1G02190

==> ATH.ALY.1x1 <==


==> ATH.ALY.1x1.anchors <==
###
AT1G54310       AL1G64530       1950

==> ATH.ALY.1x1.blocks <==
AT1G01010       AL1G11530
AT1G01020       AL1G11510

==> ATH.ALY.1x1.lifted.anchors <==
###
AT1G54310       AL1G64530       1950

==> ATH.ALY.ortholog <==
AT1G01010       AL1G11530
AT1G01020       AL1G11510

==> ATH.ALY.rbh <==
AT1G01010       AL1G11530       1.00
AT1G01020       AL1G11510       1.00
```



```bash
$ diff -y ATH.ALY.1x1.lifted.anchors ATH.ALY.lifted.anchors | head -n 2
```
success
```file
###                                                             ###
AT1G54310       AL1G64530       1950                            AT1G54310       AL1G64530       1950
```


```bash
$ wc -l ATH.ALY.1x1.lifted.anchors ATH.ALY.lifted.anchors
```
success
```file
  38878 ATH.ALY.1x1.lifted.anchors
  37122 ATH.ALY.lifted.anchors
  76000 total
```



### ALY ATH Process
#### Execute
```bash
$ python -m jcvi.compara.catalog ortholog --full ALY ATH
```

#### Output
success
**Output Log**
```log
13:46:03 [base] lastdb ATH ATH.cds
13:46:14 [base] lastal -u 0 -P 16 -i3G -f BlastTab ATH ALY.cds >ALY.ATH.last
13:46:41 [synteny] Assuming --qbed=ALY.bed --sbed=ATH.bed
13:46:41 [base] Load file `ALY.bed`
13:46:42 [base] Load file `ATH.bed`
13:46:42 [blastfilter] Load BLAST file `ALY.ATH.last` (total 484520 lines)
13:46:42 [base] Load file `ALY.ATH.last`
13:46:46 [blastfilter] running the cscore filter (cscore>=0.70) ..
13:46:46 [blastfilter] after filter (337836->30301) ..
13:46:46 [blastfilter] running the local dups filter (tandem_Nmax=10) ..
13:46:46 [blastfilter] after filter (30301->26428) ..
13:46:47 [synteny] Assuming --qbed=ALY.bed --sbed=ATH.bed
13:46:47 [base] Load file `ALY.bed`
13:46:47 [base] Load file `ATH.bed`
13:46:47 [base] Load file `ALY.ATH.last.filtered`
13:46:47 [synteny] A total of 26428 BLAST imported from `ALY.ATH.last.filtered`.
13:46:47 [synteny] Chaining distance = 20
13:46:48 [base] Load file `ALY.ATH.anchors`
A total of 22579 (NR:22390) anchors found in 125 clusters.
Stats: Min=4 Max=2148 N=125 Mean=180.632 SD=419.992200613 Median=23.0 Sum=22579
NR stats: Min=4 Max=2141 N=125 Mean=179.12 SD=417.722541408 Median=23.0 Sum=22390
13:46:48 [synteny] Assuming --qbed=ALY.bed --sbed=ATH.bed
13:46:48 [base] Load file `ALY.bed`
13:46:49 [base] Load file `ATH.bed`
13:46:49 [base] Load file `ALY.ATH.anchors`
number of variables (125), number of constraints (100)
13:46:49 [base] `/home/hemzy/School/mcscan/athaly/test/work` not found. Creating new.
13:46:49 [lpsolve] write MIP instance to `/home/hemzy/School/mcscan/athaly/test/work/data.lp`
13:46:49 [base] scip -f /home/hemzy/School/mcscan/athaly/test/work/data.lp -l /home/hemzy/School/mcscan/athaly/test/work/data.lp.out >/dev/null
/bin/bash: scip: command not found
13:46:49 [lpsolve] You need to install program `scip` [http://scip.zib.de/]
SCIP fails... trying GLPK
13:46:49 [lpsolve] write MIP instance to `/home/hemzy/School/mcscan/athaly/test/work/data.lp`
13:46:49 [base] glpsol --cuts --fpump --lp /home/hemzy/School/mcscan/athaly/test/work/data.lp -o /home/hemzy/School/mcscan/athaly/test/work/data.lp.out -w /home/hemzy/School/mcscan/athaly/test/work/data.lp.list >/dev/null
/bin/bash: glpsol: command not found
13:46:49 [lpsolve] You need to install program `glpsol` [http://www.gnu.org/software/glpk/]
13:46:49 [quota] Selected 0 blocks.
13:46:49 [quota] Screened blocks ids written to `ALY.ATH.1x1`.
13:46:49 [base] Load file `ALY.ATH.anchors`
13:46:49 [base] Load file `ALY.ATH.1x1`
13:46:49 [base] Load file `ALY.bed`
13:46:50 [base] Load file `ATH.bed`
13:46:50 [synteny] Before: 125 blocks, After: 125 blocks
13:46:50 [synteny] Assuming --qbed=ALY.bed --sbed=ATH.bed
13:46:50 [base] Load file `ALY.bed`
13:46:51 [base] Load file `ATH.bed`
13:46:51 [base] Load file `ALY.ATH.last`
13:46:54 [synteny] A total of 337836 BLAST imported from `ALY.ATH.last`.
13:46:55 [base] Load file `ALY.ATH.1x1.anchors`
13:46:55 [synteny] A total of 22579 anchors imported.
13:46:56 [synteny] 16237 new pairs found.
13:46:56 [synteny] Removed 3 existing anchors.
13:46:56 [synteny] Corrected scores for 719 anchors.
13:46:56 [synteny] Anchors written to `ALY.ATH.1x1.lifted.anchors`.
13:46:56 [base] Load file `ALY.ATH.1x1.lifted.anchors`
A total of 38813 (NR:25063) anchors found in 125 clusters.
Stats: Min=5 Max=3461 N=125 Mean=310.504 SD=696.508821182 Median=44.0 Sum=38813
NR stats: Min=4 Max=2331 N=125 Mean=200.504 SD=454.967860386 Median=26.0 Sum=25063
13:46:56 [base] Load file `ALY.bed`
13:46:57 [base] Load file `ALY.ATH.1x1.lifted.anchors`
Chain started: 125 blocks
Chain 0: score=24827 49 blocks remained..
13:46:57 [synteny] MCscan blocks written to `ALY.ATH.1x1.blocks`.
13:46:57 [base] Load file `ATH.bed`
13:46:58 [base] Load file `ALY.ATH.1x1.lifted.anchors`
Chain started: 125 blocks
Chain 0: score=24283 59 blocks remained..
13:46:58 [synteny] MCscan blocks written to `ATH.ALY.1x1.blocks`.
13:46:59 [base] Load file `ALY.ATH.last`
13:46:59 [blast] Register best scores ..
13:47:00 [base] Load file `ALY.ATH.last`
13:47:03 [base] Load file `ALY.ATH.rbh`
13:47:03 [base] Imported 22847 records from `ALY.ATH.rbh`.
13:47:03 [base] Load file `ALY.ATH.rbh`
13:47:03 [base] Imported 22768 records from `ALY.ATH.rbh`.
13:47:03 [catalog] Recruited 917 pairs from RBH.
13:47:03 [base] Load file `ALY.ATH.rbh`
13:47:03 [base] Imported 22847 records from `ALY.ATH.rbh`.
13:47:03 [base] Load file `ALY.ATH.rbh`
13:47:03 [base] Imported 22768 records from `ALY.ATH.rbh`.
13:47:03 [catalog] Recruited 1202 pairs from RBH.
```

**Files outputted**
info
Some files were omitted.

success
**Files Outputted**
```file
ALY.ATH.1x1          
ALY.ATH.1x1.lifted.anchors  
ALY.ATH.last.filtered              
ATH.ALY.ortholog  
ALY.ATH.1x1.anchors  
ALY.ATH.anchors             
ALY.ATH.ortholog       
ALY.ATH.1x1.blocks               
ALY.ATH.rbh            
ATH.ALY.1x1.blocks
ALY.ATH.last
```


**Inspect**
```bash
$ head -n 2 ALY.ATH.1x1 ALY.ATH.1x1.lifted.anchors ALY.ATH.last.filtered ATH.ALY.ortholog ALY.ATH.1x1.anchors ALY.ATH.anchors ALY.ATH.ortholog ALY.ATH.1x1.blocks ALY.ATH.rbh ATH.ALY.1x1.blocks && head -v -n 17 ATH.ALY.last
```

success
**Output**

```file
==> ALY.ATH.1x1 <==


==> ALY.ATH.1x1.lifted.anchors <==
###
AL1G11550       AT1G02210       210

==> ALY.ATH.last.filtered <==
AL2G25500       AT1G67120       95.80   16212   636     5       1       16176   1       16203   0       2.34e+04
AL3G11530       AT3G02260       97.50   14980   341     2       276     15222   318     15297   0       2.25e+04

==> ATH.ALY.ortholog <==
AT1G01010       AL1G11530
AT1G01020       AL1G11510

==> ALY.ATH.1x1.anchors <==
###
AL1G11550       AT1G02210       210

==> ALY.ATH.anchors <==
###
AL1G11550       AT1G02210       210

==> ALY.ATH.ortholog <==
AL1G10010       AT1G02205
AL1G10020       AT1G02190

==> ALY.ATH.1x1.blocks <==
AL1G10010       AT1G02205
AL1G10020       AT1G02190

==> ALY.ATH.rbh <==
AL1017U10010    AT3G22250       1.00
AL103U10020     AT2G32120       1.00

==> ATH.ALY.1x1.blocks <==
AT1G01010       AL1G11530
AT1G01020       AL1G11510
==> ATH.ALY.last <==
# LAST version 921
#
# a=7 b=1 A=7 B=1 e=29 d=20 x=28 y=9 z=28 D=1e+06 E=13927.7
# R=10 u=0 s=2 S=0 M=0 T=0 m=10 l=1 n=10 k=1 w=1000 t=0.910239 j=3 Q=0
# ALY
# Reference sequences=31073 normal letters=35899637
# lambda=1.09602 K=0.335388
#
#    A  C  G  T
# A  1 -1 -1 -1
# C -1  1 -1 -1
# G -1 -1  1 -1
# T -1 -1 -1  1
#
# Fields: query id, subject id, % identity, alignment length, mismatches, gap opens, q. start, q. end, s. start, s. end, evalue, bit score
# batch 0
ATCG00500       AL2G21530       97.48   1467    25      1       1       1467    1       1455    0       2.19e+03
```


```bash
$ diff -y ALY.ATH.1x1.lifted.anchors ALY.ATH.lifted.anchors | head -n 2
```
success
```file
###                                                             ###
AL1G11550       AT1G02210       210                             AL1G11550       AT1G02210       210
```


```bash
$ wc -l ALY.ATH.1x1.lifted.anchors ALY.ATH.lifted.anchors
```
success
```
  38938 ALY.ATH.1x1.lifted.anchors
  37181 ALY.ATH.lifted.anchors
  76119 total
```


## Fractionation Loss
info
Shows comparison between lyrata and thaliana. Shows genes not found between the two species, could mean tandem duplication, gene gain, or gene loss.


**Input**
info
Extract the likely gene loss between two genomes using the command below:
```bash
$ python -m jcvi.compara.fractionation loss <specie_a.specie_b.1x1.il.blocks>
```
It requires a preliminary step, a `il.blocks` file which contains synteny blocks on a reference bed. The command is shown below:
```bash
$ python -m jcvi.compara.synteny mcscan <specie_a.bed> <specie_a>.<specie_b>.1x1.lifted.anchors --iter=1 -o <specie_a>.<specie_b>.1x1.i1.blocks
```


info
The `fractionation loss` output is logged, but isn't saved into a file automatically. The output will be piped into the `cat` utility and saved into a file. The command below shows how:
```bash
<python_program> | cat > <output_rename>
```


### ATH-ALY Fractionation Loss
**Execute**
```bash
$ python -m jcvi.compara.synteny mcscan ATH.bed ATH.ALY.1x1.lifted.anchors --iter=1 -o ATH.ALY.1x1.i1.blocks
```
```bash
$ python -m jcvi.compara.fractionation loss ATH.ALY.1x1.i1.blocks | cat > ATH.ALY.fractionation_loss.txt
```
```
$ head -n 2 ATH.ALY.fractionation_loss.txt
```
success
**Output**
```file
Chr1    AT1G01010       AL1G11530
Chr1    AT1G01020       AL1G11510
```


#### Finding the Amount of Losses
info
The file shows genes that aren't found from reference genome. For example, the second column shows all of reference gene ID, but the third column shows gene ID's that is shared and not shared (as `[NF]` or `.`).

Example:
```file
Chr5    AT5G67245       [NF]scaffold_8:22382565-22431546
```
The first column is the chromosome or scaffold of the file, the second column is the reference gene ID, the third column is another genome's gene ID, which match or not match to reference sequences. 


info
To isolate columns, we can use `awk`:
```bash
$ awk '{print $<specify column number>}' <file>
```
To output certain characters, we can use `grep`:
```bash
$ grep <character/pattern>
```


info
To count not found genes, the `[NF]` is searched and counted. The command below does this:
```bash
$ awk '{print $3}' <fractionation loss output> | grep [NF] | wc -l > ATH.ALY.fractionation_loss_NF.txt
```


**Execute**
```bash
$ awk '{print $3}' ATH.ALY.fractionation_loss.txt | grep [NF] | wc -l > ATH.ALY.fractionation_loss_NF.txt
```
```bash
$ head ATH.ALY.fractionation_loss_NF.txt
```
success
**Output**
```file
4188
```


**Execute**
```bash
$ awk '{print $3}' ATH.ALY.fractionation_loss.txt | grep [.] | wc -l > ATH.ALY.fractionation_loss_._.txt
```
```bash
$ head ATH.ALY.fractionation_loss_._.txt
```
success
**Output**
```file
784
```


### ALY-ATH Fractionation Loss
**Execute**
```bash
$ python -m jcvi.compara.synteny mcscan ALY.bed ALY.ATH.1x1.lifted.anchors --iter=1 -o ALY.ATH.1x1.i1.blocks
```
```bash
$ python -m jcvi.compara.fractionation loss ALY.ATH.1x1.i1.blocks | cat > ALY.ATH.fractionation_loss.txt
```
info
Prints 3 matching patterns of NF.
```bash
$ grep [NF] -m 3 ALY.ATH.fractionation_loss.txt
```

success
```file
scaffold_1      AL1G10030       [NF]Chr1:393522-438010
scaffold_1      AL1G10102       [NF]Chr1:379983-424456
scaffold_1      AL1G10150       [NF]Chr1:350195-409808
```


```bash
$ awk '{print $3}' ALY.ATH.fractionation_loss.txt | grep [NF] | wc -l > ALY.ATH.fractionation_loss_NF.txt
$ head ALY.ATH.fractionation_loss_NF.txt
```
success
**Output**
```file
5448
```


```
$ awk '{print $3}' ALY.ATH.fractionation_loss.txt | grep [.] | wc -l > ALY.ATH.fractionation_loss_._.txt
$ head ALY.ATH.fractionation_loss_._.txt
```
success
**Output**
```file
1378
```


## Finding Tandem Duplication
info
Tandem clusters, or tandem genes, are repeat genes adjacent to each other. This could be explained by divergence of species and recombination. Explanation of tandem genes or clustering is found in the [citation section](https://hackmd.io/IyT4TYMcSB-CsMZMG1Njig?both#Citations).

The jcvi program used to find tandem duplications requires the `last` `cds` and `bed` files. The `last` file will be made as well as searching for the tandem clusters for the genomes.


info
Create a `last file` for tandem search with the following command below:
```bash 
$ python -m jcvi.compara.catalog ortholog <specie_a> <specie_a>
```
The command below finds and prints comma-separated tandem genes.
```bash
$ python -m jcvi.compara.catalog tandem <specie_a>.<specie_a>.last.P98L0.inverse <specie>.cds <specie>.bed -o <output rename>
```


### Finding Tandem Duplication in ATH
#### Synteny Search Precursor
```bash
$ python -m jcvi.compara.catalog ortholog ATH ATH
```
success
**Output Log**
```file
08:50:07 [base] lastdb ATH ATH.cds
08:50:16 [base] lastal -u 0 -P 16 -i3G -f BlastTab ATH ATH.cds >ATH.ATH.last
08:50:38 [synteny] Assuming --qbed=ATH.bed --sbed=ATH.bed
08:50:38 [synteny] Looks like self-self comparison.
08:50:38 [base] Load file `ATH.bed`
08:50:38 [base] Load file `ATH.bed`
08:50:39 [blastfilter] Load BLAST file `ATH.ATH.last.P98L0.inverse` (total 413298 lines)
08:50:39 [base] Load file `ATH.ATH.last.P98L0.inverse`
08:50:41 [blastfilter] running the cscore filter (cscore>=0.70) ..
08:50:41 [blastfilter] after filter (146803->13431) ..
08:50:41 [blastfilter] running the local dups filter (tandem_Nmax=10) ..
08:50:41 [blastfilter] after filter (13431->11127) ..
08:50:42 [synteny] Assuming --qbed=ATH.bed --sbed=ATH.bed
08:50:42 [synteny] Looks like self-self comparison.
08:50:42 [base] Load file `ATH.bed`
08:50:42 [base] Load file `ATH.bed`
08:50:42 [base] Load file `ATH.ATH.last.P98L0.inverse.filtered`
08:50:42 [synteny] A total of 9855 BLAST imported from `ATH.ATH.last.P98L0.inverse.filtered`.
08:50:42 [synteny] Chaining distance = 20
08:50:42 [base] Load file `ATH.ATH.anchors`
A total of 2914 (NR:2905) anchors found in 273 clusters.
Stats: Min=4 Max=71 N=273 Mean=10.673992674 SD=8.37184916357 Median=7.0 Sum=2914
NR stats: Min=4 Max=71 N=273 Mean=10.641025641 SD=8.35582762857 Median=7.0 Sum=2905
08:50:42 [synteny] Looks like self-self comparison.
08:50:42 [base] Load file `ATH.bed`
08:50:43 [base] Load file `ATH.bed`
08:50:43 [base] Load file `ATH.ATH.last.P98L0.inverse`
08:50:46 [synteny] A total of 139295 BLAST imported from `ATH.ATH.last.P98L0.inverse`.
08:50:46 [base] Load file `ATH.ATH.anchors`
08:50:46 [synteny] A total of 2914 anchors imported.
08:50:46 [synteny] 1199 new pairs found.
08:50:46 [synteny] Removed 0 existing anchors.
08:50:46 [synteny] Corrected scores for 49 anchors.
08:50:46 [synteny] Anchors written to `ATH.ATH.lifted.anchors`.
08:50:46 [base] Load file `ATH.ATH.lifted.anchors`
A total of 4113 (NR:3273) anchors found in 273 clusters.
Stats: Min=4 Max=89 N=273 Mean=15.0659340659 SD=12.4519314869 Median=11.0 Sum=4113
NR stats: Min=4 Max=78 N=273 Mean=11.989010989 SD=9.35012233431 Median=9.0 Sum=3273
```

**Files Outputted**
info
Some files were omitted.


success
**Files Outputted**
```file
ATH.ATH.anchors
ATH.ATH.last
ATH.ATH.last.P98L0.inverse
ATH.ATH.last.P98L0.inverse.filtered
ATH.ATH.lifted.anchors
ATH.ATH.pdf
```


**Inspect**
```bash
$ head -n 2 ATH.ATH.anchors ATH.ATH.last.P98L0.inverse ATH.ATH.last.P98L0.inverse.filtered ATH.ATH.lifted.anchors && head -v -n 17 ATH.ATH.last
```

success
**Output**
```file
==> ATH.ATH.anchors <==
###
AT1G21540       AT1G77240       1390

==> ATH.ATH.last.P98L0.inverse <==
ATCG00890       ATMG01320       62.75   153     57      0       313     465     95      247     6.7e-09 63.2
ATCG01250       ATMG01320       62.75   153     57      0       313     465     95      247     6.7e-09 63.2

==> ATH.ATH.last.P98L0.inverse.filtered <==
AT1G36160       AT1G36180       90.17   6763    653     2       3       6765    318     7068    0       8.57e+03
AT1G80070       AT4G38780       88.99   6769    733     2       199     6967    286     7042    0       8.33e+03

==> ATH.ATH.lifted.anchors <==
###
AT1G21540       AT1G77240       1390
==> ATH.ATH.last <==
# LAST version 712
#
# a=7 b=1 A=7 B=1 e=29 d=20 x=28 y=9 z=28 D=1e+06 E=14849.6
# R=10 u=0 s=2 S=0 T=0 m=10 l=1 n=10 k=1 i=3221225472 w=1000 t=0.910239 j=3 Q=0
# ATH
# Reference sequences=27654 normal letters=33671049
# lambda=1.09602 K=0.335388
#
#    A  C  G  T
# A  1 -1 -1 -1
# C -1  1 -1 -1
# G -1 -1  1 -1
# T -1 -1 -1  1
#
# Fields: query id, subject id, % identity, alignment length, mismatches, gap opens, q. start, q. end, s. start, s. end, evalue, bit score
# batch 0
ATCG00500       ATCG00500       100.00  1467    0       0       1       1467    1       1467    0       2.32e+03
```


**ATH-ATH Visualization**
![](https://i.imgur.com/uSLsWpl.jpg)

#### Tandem Finder
```bash
$ python -m jcvi.compara.catalog tandem ATH.ATH.last.P98L0.inverse ATH.cds ATH.bed -o ATH.tandemraw
```

success
**Output Log**
```log
09:12:25 [base] Load file `ATH.cds`
09:12:26 [base] Load file `ATH.bed`
Proximal paralogues (dist=3):
Total 3533 genes in 1366 families
Longest families (15): AT3G21940,AT3G21945,AT3G21960,AT3G21970,AT3G21980,AT3G21990,AT3G22000,AT3G22010,AT3G22020,AT3G22030,AT3G22040,AT3G22050,AT3G22053,AT3G22057,AT3G22060
```


**Files Outputted**
success
**Files Outputted**
```file
ATH.tandemraw
```


**Inspect**
```bash
$ head -n 1 ATH.tandemraw
```
success
```file
AT1G01580,AT1G01590
```


### Finding Tandem Duplication in ALY
#### Synteny Search Precursor
```bash
$ python -m jcvi.compara.catalog ortholog ALY ALY
```
success
**Output Log**
```file
09:40:56 [base] lastdb ALY ALY.cds
09:41:05 [base] lastal -u 0 -P 16 -i3G -f BlastTab ALY ALY.cds >ALY.ALY.last
09:41:27 [synteny] Assuming --qbed=ALY.bed --sbed=ALY.bed
09:41:27 [synteny] Looks like self-self comparison.
09:41:27 [base] Load file `ALY.bed`
09:41:27 [base] Load file `ALY.bed`
09:41:27 [blastfilter] Load BLAST file `ALY.ALY.last.P98L0.inverse` (total 491566 lines)
09:41:27 [base] Load file `ALY.ALY.last.P98L0.inverse`
09:41:30 [blastfilter] running the cscore filter (cscore>=0.70) ..
09:41:30 [blastfilter] after filter (172626->15005) ..
09:41:31 [blastfilter] running the local dups filter (tandem_Nmax=10) ..
09:41:31 [blastfilter] after filter (15005->12715) ..
09:41:31 [synteny] Assuming --qbed=ALY.bed --sbed=ALY.bed
09:41:31 [synteny] Looks like self-self comparison.
09:41:31 [base] Load file `ALY.bed`
09:41:31 [base] Load file `ALY.bed`
09:41:31 [base] Load file `ALY.ALY.last.P98L0.inverse.filtered`
09:41:31 [synteny] A total of 11266 BLAST imported from `ALY.ALY.last.P98L0.inverse.filtered`.
09:41:31 [synteny] Chaining distance = 20
09:41:32 [base] Load file `ALY.ALY.anchors`
A total of 3254 (NR:3241) anchors found in 172 clusters.
Stats: Min=4 Max=151 N=172 Mean=18.9186046512 SD=25.1713731441 Median=9.0 Sum=3254
NR stats: Min=4 Max=149 N=172 Mean=18.8430232558 SD=25.1186442416 Median=9.0 Sum=3241
09:41:32 [synteny] Looks like self-self comparison.
09:41:32 [base] Load file `ALY.bed`
09:41:32 [base] Load file `ALY.bed`
09:41:32 [base] Load file `ALY.ALY.last.P98L0.inverse`
09:41:35 [synteny] A total of 163377 BLAST imported from `ALY.ALY.last.P98L0.inverse`.
09:41:35 [base] Load file `ALY.ALY.anchors`
09:41:35 [synteny] A total of 3254 anchors imported.
09:41:35 [synteny] 1837 new pairs found.
09:41:35 [synteny] Removed 0 existing anchors.
09:41:35 [synteny] Corrected scores for 65 anchors.
09:41:35 [synteny] Anchors written to `ALY.ALY.lifted.anchors`.
09:41:35 [base] Load file `ALY.ALY.lifted.anchors`
A total of 5091 (NR:3885) anchors found in 172 clusters.
Stats: Min=4 Max=217 N=172 Mean=29.5988372093 SD=37.2102230082 Median=16.0 Sum=5091
NR stats: Min=4 Max=181 N=172 Mean=22.5872093023 SD=29.7606431871 Median=12.0 Sum=3885
```

**Files Outputted**
info
Some files were omitted.


success
**Files Outputted**
```file
ALY.ALY.anchors
ALY.ALY.last.P98L0.inverse
ALY.ALY.last.P98L0.inverse.filtered
ALY.ALY.lifted.anchors
ALY.ALY.last
ALY.ALY.pdf
```


**Inspect**
```bash
$ head -n 2 ALY.ALY.anchors ALY.ALY.last.P98L0.inverse ALY.ALY.last.P98L0.inverse.filtered  ALY.ALY.lifted.anchors && head -v -n 17 ALY.ALY.last
```

success
**Output**
```file
==> ALY.ALY.anchors <==
###
AL1G26080       AL1G38880       115

==> ALY.ALY.last.P98L0.inverse <==
AL706U10010     AL1G18750       76.74   86      20      0       516     601     786     871     4.3e-12 74.3
AL706U10010     AL1G18750       75.86   87      21      0       516     602     780     866     1.3e-11 72.7

==> ALY.ALY.last.P98L0.inverse.filtered <==
AL3G50950       AL7G14960       87.97   9682    1153    3       1       9673    1       9679    0       1.16e+04
AL1G39310       AL1G41060       96.97   7695    197     5       1       7695    1       7659    0       1.14e+04

==> ALY.ALY.lifted.anchors <==
###
AL1G26080       AL1G38880       115
==> ALY.ALY.last <==
# LAST version 712
#
# a=7 b=1 A=7 B=1 e=29 d=20 x=28 y=9 z=28 D=1e+06 E=13927.7
# R=10 u=0 s=2 S=0 T=0 m=10 l=1 n=10 k=1 i=3221225472 w=1000 t=0.910239 j=3 Q=0
# ALY
# Reference sequences=31073 normal letters=35899637
# lambda=1.09602 K=0.335388
#
#    A  C  G  T
# A  1 -1 -1 -1
# C -1  1 -1 -1
# G -1 -1  1 -1
# T -1 -1 -1  1
#
# Fields: query id, subject id, % identity, alignment length, mismatches, gap opens, q. start, q. end, s. start, s. end, evalue, bit score
# batch 0
AL706U10010     AL706U10010     100.00  1503    0       0       1       1503    1       1503    0       2.38e+03
```


**ALY-AY Visualization**
![](https://i.imgur.com/wEWzgR1.jpg)


#### Tandem Finder
```bash
$ python -m jcvi.compara.catalog tandem ALY.ALY.last.P98L0.inverse ALY.cds ALY.bed -o ALY.tandemraw
```

success
**Output Log**
```log
10:11:01 [base] Load file `ALY.cds`
10:11:03 [base] Load file `ALY.bed`
Proximal paralogues (dist=3):
Total 4122 genes in 1574 families
Longest families (13): AL1G45470,AL1G45480,AL1G45490,AL1G45510,AL1G45520,AL1G45540,AL1G45550,AL1G45560,AL1G45570,AL1G45580,AL1G45590,AL1G45600,AL1G45610
```


**Files Outputted**
success
**Files Outputted**
```file
ALY.tandemraw
```


**Inspect**
```bash
$ head -n 1 ALY.tandemraw
```
success
```file
AL108U10020,AL108U10040
```


## Classifying Tandem Gene Clusters
warning
:warning: Under Construction. Make python script that can accept any input by specification example: 
```bash
$ python <script> <file_name> <file_name2> 
```
So that the "Create Python Script" is used once, and then "ATH" and "ALY" sections are smaller and non redundant. Currently, in the process of creating a BETTER python script.


info
This section will create a file which identifies the tandem clusters with gene family names.

The file created will be tab-separated and take on the following form:
```file
CountedClusters MatchingGeneName and ID ActualTandemClusters
<specie_a>_TD_Cluster_<line_number>        <Gene ID Name>      <Tandem Genes...>
```


### ATH
#### Create Python Script
info
A script will be made to take input from files and output desired parts of a file. A python script can be made easily with the `.py` extension. Any text writers can be used to create the file for the script such as `cat`:
```bash
$ cat > <name_output>.py
```

**Execute**
```python
$ cat > main.py
#Use awk script to extract the important columns/data from the reference file.
import subprocess
COMMAND = "awk -F '\t' -v OFS='\t' '{print $2, $NF}' ALYannotation.txt > ALYgeneID.txt.reformatted"

subprocess.call(COMMAND, shell=True)

#To grab the referene file > dictionary. (Dictionary Function)
TandRefID = {}
with open("ALYgeneID.txt.reformatted", "r") as f:
  for line in f:
    val,key = line.split('\t')
    TandRefID[key.strip()] = val.strip()

#To grab the tandem clusters and transforms it > line by line lists. (List Function)
TandClustList = [i.strip().split(',') for i in open("ALY.tandemraw").readlines()]

#To compare the  list (tandem clusters) to the dictionary (reference) line by line (Matching Function)
###
#Resulting Output
matchedRefClust = open('output.txt', 'a')
matchedRefClust.write("CountedClusters\tMatchingGeneName and ID\tActualTandemClusters\n")
#numbers used to print the column
number = 0
for elem in TandClustList:
  for key, val in TandRefID.items():
    for i in elem:
      if val == i:
        number += 1
        geneid = key
        genenum = val
        tandem = '\t'.join(elem)
        matchedRefClust.write("ALY_TD_Cluster_%s\t%s\t%s\t%s\n" % (number, geneid, genenum, tandem))
###
```
info
Use `ctrl + d` to save and exit.


#### Run Python Script
info
Python scripts can run by first caling `python` and then placing the script in front in linux terminal.
```bash
$ python <script_file>
```


**Execute**
warning
:warning: This assumes the script to run on the current directory which holds the annotation and tandemraw files. Make sure to rename the files to which the script is referring to. 

```bash
$ python main.py
```

#### Output
```bash
$ head -n 2 output.txt
```
success
**Output**
```file
CountedClusters MatchingGeneName and ID ActualTandemClusters
ATH_TD_Cluster_1        ferric reduction oxidase 1      AL1G10790       AL1G10800       AL1G10810
```


### ALY




## Installation Procedure
warning
Instruction for dependencies were downloaded from this [reference](https://hackmd.io/_7OKeIzTTVuX4YGVc6CkBQ).
:warning: Under construction 


## File explanation
*Resulting files can be found in the results folder. A link is provided to access full data: https://drive.google.com/open?id=1OQ99xQWayCOH-GRorPm3u2d1PZmxsuU9*

### FASTA
info
A FASTA (`fa`) file includes nucleotide or amino acid sequence information. The National Center for Biotechnology Information's (NCBI) Basic Local Alignmnent Search Tool (BLAST) is used for aligning and comparing FASTA sequences. The `cds` represents the file is read from a protein-coding sequence. 

The `fasta` headers, followed by the `>` greater than sign, contains the description (unique identifier) for the sequence information. The example table below describes each header:

|Header|example |Description|
|--- | --- | ---|
|<geneid>|AL706U10010.t1| GeneID
|pacid|pacid=35918146| Internal ID for phytozome
|polypeptide|polypeptide=AL706U10010.t1| ID for polypeptide version
|locus|locus=AL706U10010| Gene position by exon  nucleotide count
|ID|ID=AL706U10010.t1.v2.1| Internal ID for phytozome
|annot-version|annot-version=v2.1| The source and version of where the annotations come from

The gene annotation is structural. The elements of the annotation is defined as such where `AL` is the type of specie, `706` is the chromosome number, `U10010` is the object type and location (starting from telomere),  and `t1` being the version. 


### GFF3
info
A Generic Feature Format 3 is a tab-delimited file which contain 9 columns of genomic characteristics.
Notes followed by `##` is a description of the file and is ignored by the analysis program such as BLAST. Each column, from 1st to last respectively, is explained in the table below:

Column | Example | Description | 
--- | ---| ---|
SeqID|Chr1|location of gene
Source| phytozomev12|program or origin of file making
Type| gene|ontology used to find the sequence
Start| 3631|beginning location of the feature described by numbers from the whole sequence
End|5899|ending location of the feature described by numbers from the whole sequence
Score| .|"semantics are ill-defined" describes either E-value or P-value
Strand| +|placement of the feature, either - or + from the landmark
Phase| .|describes whether which codon begins the sequence/region of the feature
Attributes|(labeled within file) |ID, Name, Alias, Parent, Target, Gap, derivative
*Source: http://gmod.org/wiki/GFF3*


### BED
info
A Browser Extensible Data file is a tab-delimited annotation track. It contains information of location for the subject.

The following table below describes the headers for each column:
Column | Description
--- | ---| ---|
chrom | chromosome name (e.g. chr1, scaffold_1)
chromStart | where the feature begins in the chrom number
chromEnd | where the feature ends in the chrom number
name | the geneID 
score | similarity and matching score for Genome Browser's Translation on a scale of 0-1000
strand | defines orientation of strand: read 5'-3' (+) or 3'-5' (-)
thickStart | starting position drawn "thickly"
thickEnd | ending position drawn "thickly"
itemRgb | color display of data within Genome Broswer
blockCount | amount of exons/blocks
blockSizes | list of block sizes
blockStarts | list of block start poisitions

*Source*: https://genome.ucsc.edu/FAQ/FAQformat.html#format1

### LASTAL
info
The `jcvi.compara.catalog ortholog` module creates the following output:
```
<specie_a>.<specie_b>.last
<specie_a>.<specie_b>.last.filtered
<specie_a>.<specie_b>.anchors
<specie_a>.<specie_b>.lifted.anchors
<specie_b>.des
<specie_b>.prj
<specie_b>.bck
<specie_b>.sds  
<specie_b>.ssp  
<specie_b>.suf
<specie_b>.tis
<specie_a>.<specie_b>.pdf
```
The module incorporates a program that does the sequence matching. `lastdb` is a program that "prepares sequences" as a input-precursor for the `lastal` program. `lastal` scans for aligning sequences from the input from `lastdb` (database) to another `.cds` file.

The `last` file 
The `last.filtered` file 
The `anchors` file 
The `lifted.anchors` file 
The `pdf` file 

The other files is supposed to be the database/reference for the specie of interest (specifically for <specie_a>). This would be the result from the `lastdb` program.

**[Source](https://hackmd.io/IyT4TYMcSB-CsMZMG1Njig?both#Citations)**


## Citations
info
**MCScan Protocol**
``` 
https://github.com/tanghaibao/jcvi/wiki/MCscan-(Python-version)
```
**JCVI**
```
Haibao Tang et al. (2015). jcvi: JCVI utility libraries. Zenodo. 10.5281/zenodo.31631.
```
**Phytozome Data: *Arabidopsis thaliana*, Araport**
```
Cheng CY, Krishnakumar V, Chan AP, Thibaud-Nissen F, Schobel S, Town CD, Araport11: a complete reannotation of the Arabidopsis thaliana reference genome., The Plant journal : for cell and molecular biology. 2017 Feb ; 89 4 789-804
```
**Phytozome Data: *Arabidopsis lyrata***
```
Rawat V, Abdelsamad A, Pietzenuk B, Seymour DK, Koenig D, Weigel D, Pecinka A, Schneeberger K, Improving the Annotation of Arabidopsis lyrata Using RNA-Seq Data., PloS one. 2015 ; 10 9 e0137391
```
**Source of subject**
```
Hu, TT., Pattyn, P., Bakker, EG., et al. The Arabidopsis lyrata genome sequence and the basis
of rapid genome size change. Nat Genet. 43, 476-481 (2011).
```
**Tandem Gene Info**
```
Graham, G. J. (1995). Tandem genes and clustered genes. Journal of theoretical biology, 175(1), 71-87.
```
**LAST Program**
```
http://last.cbrc.jp/doc/lastdb.html
http://last.cbrc.jp/doc/lastdb.html
```