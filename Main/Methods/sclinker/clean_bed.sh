#!/bin/bash
# clean bed files 
# Rachel Brouwer 31/3/23 simplified calls to bedtools

input_cell=$2  #sclinker_beds/{Celltype} [directory where bed files are located]
tissue=$1
names=`basename $input_cell/*${tissue}.bed | cut -f 1 -d '.'`

for name in $names
do
bedtools sort -i $input_cell/$name.bed > $input_cell/$name.2.bed
bedtools merge -i $input_cell/$name.2.bed -c 4 -o max > $input_cell/$name.3.bed
mv $input_cell/$name.3.bed $input_cell/$name.bed
rm $input_cell/$name.2.bed
done

touch ${input_cell}/${name}_bed_cleaned.touch
