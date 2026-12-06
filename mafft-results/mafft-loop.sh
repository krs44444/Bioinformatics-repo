#!/bin/bash

for file in /u/erdos/students/kr40/bioinfoanalysis/*.fasta
do
	/u/erdos/students/kr40/mafft-linux64/mafft.bat --auto $file > $file.mafft.fasta
done
