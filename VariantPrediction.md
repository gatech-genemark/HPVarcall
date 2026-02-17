## Project: HPV variant calling  
Alex Lomsadze  
: Georgia Institute of Technology  

Authors  
: Georgia Tech: Alex Lomsadze, Mark Borodovsky  
CDC: Rajeevan Mangalathu, Elizabeth Unger  

Publication in preparation 2025

---
## Variant prediction
1. Input files
2. Variant prediction
3. Output files
---
### 1. Input files

Two input files are required for variant calling:
- sequence/s file in FASTA format
- table with genotyping information


The file with sequences should be in FASTA format with a unique sequence identifier on the definition line. The first word after the ">" symbol should be sequence ID:
```
> ID any-text-is-allowed-after
```

The second file is a two-column table with a white-space separator. The first column is the sequence ID from the FASTA file, and the second column is the HPV type of the sequence. For example:
```
# sequence-ID	type-ID
seq1	HPV_16
seq2	HPV_6
```
### 2. Variant prediction

Run the variant prediction code:

Usage:  bin/variant.pl  --seq [file name]  --tbl [file name] --out [file name]
Required options:
  --seq [file name]  input sequence/s in FASTA format
  --tbl [file name]  genotyping table
  --out [file name]  output tables with assigned variant labels
Optional parameters:
   --tmp [folder name]  folder for temporary files
   --verbose
   --debug

Variant predictions will be in the output file "variant.out".

---
### 3. Output files
The main output file was specified on the command line by option "--out".  

For every input sequence file, the software will check if the variant model for the specified HPV type is included in the package. If the model is available, then a prediction will be made, and two lines will be included into the output file.
- first line with header
- second line with prediction

For example:
```
SeqID   BestVariant     variant A1      variant A2      variant B1      variant B2      variant C1      variant C2      variant C3
1_HPV_31.c8     A1      1.0000  0.0000  0.0000  0.0000  0.0000  0.0000  0.0000

SeqID   BestVariant     variant A1      variant A2      variant A3      variant B1      variant C1
1_HPV_33.c8     A2      0.0000  1.0000  0.0000  0.0000  0.0000
```

The temporary folder is created in the current working directory.

To format this file to a slightly more readable format to use in Excel (seperate sequence ID and hpv type into seperate columns), there is an output file `variant_formatted.out`:


Output will look like this:
```
SeqID   HPV_type        BestVariant     variant A1      variant A2      variant B1      variant B2      variant C1      variant C2      variant C3
1       HPV_31  A1      1.0000  0.0000  0.0000  0.0000  0.0000  0.0000  0.0000
SeqID   HPV_type        BestVariant     variant A1      variant A2      variant A3      variant B1      variant C1
1       HPV_33  A2      0.0000  1.0000  0.0000  0.0000  0.0000

```
You can open this file in Excel to view and visualize results.

---

A quick way to get a count of your predicted variants can be done using the following command:
> Note: this selects samples 1-8 because they are the experimental values in the cost datasets. This may need to be adjusted if you have a different setup.
```
awk 'BEGIN {FS=OFS="\t"} $1 != "SeqID" && $1 < 9 { print $2, $3 }' variant_formatted.out | sort | uniq -c
```


