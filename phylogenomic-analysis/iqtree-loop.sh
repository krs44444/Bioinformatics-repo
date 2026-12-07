#!/bin/bash
for file in *mafft.fasta; do 
	iqtree2 -s "$file" -m MFP -B 1000 -bnni -T 5
done
