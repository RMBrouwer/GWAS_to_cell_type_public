#!/bin/bash
#SBATCH -n 1
#SBATCH -t 8:00:00

module load 2022
module add R/4.2.1-foss-2022a

dataset_id=$1
tissue=$2

# set these directories 
basedir=/project/prjsbrouwer2/single_cell/sclinker_pipeline
bimfile_path=/project/prjsbrouwer2/single_cell/sclinker_pipeline/reference_data/1000G_EUR_Phase3_plink
ldsc_path=/home/brouwer2/sources/ldsc


script_dir=${basedir}/scripts
geneset_dir=${basedir}/preprocessing/scRNA/processed_sclinker_files
reference_dir=${basedir}/reference_data
hapmap=${reference_dir}/baseline_v2.1_snplists

# get the name of the scRNA dataset and create files per celltype in a temp directory
genesetfile=${dataset_id}_genescores.csv
tempdir=${basedir}/tempfiles_${dataset_id}
bed_dir=${basedir}/bedfiles/${dataset_id}
logfile=${tempdir}/geneset_to_annot.log
if [ -f ${logfile} ] 
then
rm ${logfile}
fi
if [ ! -d ${tempdir} ]
then 
mkdir ${tempdir}
fi
if [ ! -d ${bed_dir} ]
then
mkdir -p ${bed_dir}
fi

# determine the cell types in the genescores file and run a separate analysis per column: 
NCells1=`head -1 ${geneset_dir}/${genesetfile} | awk -F',' '{ print NF }'`
for n in $(eval echo "{2..${NCells1}}")
do
# reformat cell names not to include spaces or slashes
ct0=`head -1 ${geneset_dir}/${genesetfile} | cut --delim , -f${n}` 
ct1="${ct0// /_}"  
ct="${ct1/'/'/-}"

outname=${tempdir}/${dataset_id}_${ct}.txt
echo ${dataset_id}_${ct}
cat ${geneset_dir}/${genesetfile} | tail -n +2 | awk -F',' -v ct=${n} '{ print $1, $ct }' > ${outname}
echo "Genes filtered out for celltype ${ct} (not the correct number of input columns):" >> ${logfile}
cat ${outname} | awk '{ if (NF != 2) print }' >> ${logfile}
cat ${outname} | awk '{ if (NF == 2) print }' > ${outname}_tempfile
mv ${outname}_tempfile ${outname}
done > ${tempdir}/${dataset_id}_TASKFILE
# this loop writes a list of celltypes for this dataset to a file; will be used in the next step 

for ll in `ls -1 ${tempdir} | sed 's/\.txt//g' | awk '{print $1}' | sort | uniq`;
do
      annot_name=`echo $ll | awk '{print $1}'`
      if [ ! -f ${bed_dir}/${dataset_id}/${ll}/ABC_Road_${tissue}.bed ]
      then
      echo "Rscript ${script_dir}/geneset_to_bed_sclinker.R --genescore_dir ${tempdir} --bed_dir $bed_dir --annot_name $annot_name --enhancer $tissue --reference_dir $reference_dir --scripts_dir ${script_dir}" 
      fi
done > ${tempdir}/temp_commandlines

# remove the joblog when the file already exists
if [ -f parallel_geneset_to_bed_jobs.log ]
then
rm parallel_geneset_to_bed_jobs.log 
fi

parallel -N 1 --delay .2 -j 15 --joblog parallel_geneset_to_bed_jobs.log --resume -a ${tempdir}/temp_commandlines 

rm ${tempdir}/temp_commandlines
for i in `ls -d ${bed_dir}/* `
do
echo "bash ${script_dir}/clean_bed.sh ${i}"
bash ${script_dir}/clean_bed.sh ${i}
done

annot_path=${basedir}/LD_annotations
annot_cell=${basedir}/LD_annotations/${dataset_id}/ 

if [ ! -d ${annot_path}/${dataset_id} ]
then
    mkdir ${annot_path}/${dataset_id}
fi

for bedline in `ls ${bed_dir}/${dataset_id}*/ABC_Road_${tissue}.bed | cut -f 1 -d '.'`;
do
	bedname=`basename $bedline`
	geneset_ct=`echo $bedline | awk -F'/' '{ print $(NF - 1) }'`
	if [ ! -d ${annot_path}/${dataset_id}/${geneset_ct}/${bedname} ]
	then
	    mkdir -p ${annot_path}/${dataset_id}/${geneset_ct}/${bedname}
	fi
	if [ ! -f ${annot_path}/${dataset_id}/${geneset_ct}/${bedname}/${bedname}.22.annot.gz ]
	then
	    echo "/usr/bin/python  ${script_dir}/bedgraph_to_annot.py --bedname ${bedname} --bedfile_path ${bed_dir}/${geneset_ct} --bimfile_path ${bimfile_path} --annot_path ${annot_path}/${dataset_id}/${geneset_ct}/${bedname}"
	fi
done > ${tempdir}/temp_commandlines

# remove joblog when the file already exists
if [ -f parallel_bed_to_annot_jobs.log ]
then
rm parallel_bed_to_annot_jobs.log
fi

# for this last part we need unload the modules, so that the correct python packages can be loaded
module unload R/4.2.1-foss-2022a
module unload 2022

parallel -N 1 --delay .2 -j 15 --joblog parallel_bed_to_annot_jobs.log --resume -a ${tempdir}/temp_commandlines 

rm ${tempdir}/temp_commandlines

for line in `cat ${tempdir}/${dataset_id}_TASKFILE | awk '{print $1}' | sort | uniq`;
do
   # change the module name (ABC_Road_${tissue})
   annot_module=ABC_Road_${tissue}

       if [ ! -d $annot_cell/${line}/$annot_module/ ]
       then
	   mkdir $annot_cell/${line}/$annot_module/
       fi
       for chrom in {1..22}
       do
       if [ ! -f $annot_cell/${line}/$annot_module/$annot_module.$chrom.l2.ldscore.gz ]
       then
	   # Rachel Brouwer 4/4/23 added loop to allow for parallel processing
	   # Rachel Brouwer 4/4/23 changed call to hm3 snps (files not provided on ldsc website, we have one not separated per chromosome
           echo "/usr/bin/python ${ldsc_path}/ldsc.py --bfile ${bimfile_path}/1000G.EUR.QC.$chrom --l2 --ld-wind-cm 1 --yes-really --annot ${annot_cell}/${line}/${annot_module}/${annot_module}.$chrom.annot.gz --print-snps ${hapmap}/snplist_chrom${chrom} --out ${annot_cell}/${line}/${annot_module}/${annot_module}.$chrom" 
       fi
       done
done > ${tempdir}/commandlist_ldscore

# remove the joblog when the file already exists
if [ -f parallel_annot_to_ldscore.log ]
then
rm parallel_annot_to_ldscore.log
fi

parallel -N 1 --delay .2 -j 15 --joblog parallel_annot_to_ldscore.log --resume -a ${tempdir}/commandlist_ldscore

rm ${tempdir}/commandlist_ldscore
