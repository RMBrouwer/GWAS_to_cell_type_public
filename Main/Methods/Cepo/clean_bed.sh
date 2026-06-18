#!/bin/bash
# clean bed files 
# Rachel Brouwer 31/3/23 simplified calls to bedtools

input_cell=$1
name=`basename $input_cell .bed`
dir=$2

cd $dir
bedtools sort -i $name.bed > $name.2.bed
bedtools merge -i $name.2.bed -c 4 -o max > $name.3.bed
cat $name.3.bed | awk '{ print "chr"$0 }' > $name.bed
rm $name.2.bed $name.3.bed


touch ${name}.bed_cleaned.touch
