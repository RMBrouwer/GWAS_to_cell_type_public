#!/bin/bash

dataset_id=$1
lvl=$2
configfile=$3

# setting directories reading the config_sclinker.json file
json=$(cat $configfile)
 
readJsonConfig() {
        echo $json | jq -r $1
}
 
basedir=$(readJsonConfig ".sclinker_home")
datadir=$(readJsonConfig ".sclinker_data")

script_dir=${basedir}/scripts

# get the name of the scRNA dataset and create files per celltype in a temp directory
genesetfile=${dataset_id}.${lvl}_genescores.csv
geneset_dir=${datadir}/preprocess_scRNA/${dataset_id}
tempdir=${datadir}/tempfiles_${dataset_id}.${lvl}
bed_dir=${datadir}/bedfiles/${dataset_id}
logfile=${tempdir}/geneset_to_annot.log

if [ -f ${logfile} ] 
then
rm ${logfile}
fi
if [ ! -d ${tempdir} ]
then 
mkdir ${tempdir}
fi

# determine the cell types in the genescores file and run a separate analysis per column: 
NCells1=`head -1 ${geneset_dir}/${genesetfile} | awk -F',' '{ print NF }'`
for n in $(eval echo "{2..${NCells1}}")
do
# reformat cell names not to include spaces or slashes
ct0=`head -1 ${geneset_dir}/${genesetfile} | cut --delim , -f${n}` 
ct1="${ct0// /_}"  
ct="${ct1/'/'/-}"

outname=${tempdir}/${ct}.txt
echo ${dataset_id}_${ct}
cat ${geneset_dir}/${genesetfile} | tail -n +2 | awk -F',' -v ct=${n} '{ print toupper($1), $ct }' > ${outname}
echo "Genes filtered out for celltype ${ct} (not the correct number of input columns):" >> ${logfile}
cat ${outname} | awk '{ if (NF != 2) print }' >> ${logfile}
cat ${outname} | awk '{ if (NF == 2) print }' > ${outname}_tempfile
mv ${outname}_tempfile ${outname}
done > ${tempdir}/${dataset_id}_TASKFILE
# this loop writes a list of celltypes for this dataset to a file; will be used in the next step 

