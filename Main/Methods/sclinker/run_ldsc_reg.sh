#!/bin/bash
#SBATCH -n 1
#SBATCH -t 4:00:00

# set these paths
# Rachel Brouwer 5/4/23: edited input paths to match our directory structure

dataset_id=$1
tissue=$2

annot_cell=sclinker_annots
baseline_version=baselineLD_v2.1
ldsc_path=/home/brouwer2/sources/ldsc
basedir=/project/prjsbrouwer2/single_cell/sclinker_pipeline

# we fix annot_module to ABC + Roadmap (as is done in the original sclinker paper)
annot_module=ABC_Road_${tissue}
reference_dir=${basedir}/reference_data
freq_path=${reference_dir}/1000G_Phase3_frq
sumstats_cell=${basedir}/preprocessing/GWAS/processed
annot_cell=${basedir}/LD_annotations/${dataset_id}
output_cell_pre=${basedir}/sclinker_out
tmpdir=${basedir}/tempfiles_${dataset_id}

IFS="
"
# make sure these files exist and edit these to match the required analyses
sumstats_taskfile=${basedir}/sclinker_sumstats.txt

# Rachel Brouwer 5/4/23: remove the annot file - we will be using all celltypes for the input dataset_id
# annot_taskfile=sclinker_annot.txt

if [ ! -d $output_cell_pre ]
then
    mkdir $output_cell_pre
fi

output_cell=$output_cell_pre/${baseline_version}

if [ ! -d $output_cell ]
then
    mkdir $output_cell
fi

# Rachel Brouwer 5/4/23: changed line to read all the cell types from the TASKFILE
for line in `cat ${tmpdir}/${dataset_id}_TASKFILE`;
do
    if [ ! -d ${annot_cell}/${line}/${annot_module} ]
    then
        echo "Error: annotation module drectory not found" > ldsc_logfile.log
        exit 100
    fi
    if [ ! -d $output_cell/$annot_module ]
    then
        mkdir $output_cell/$annot_module
    fi

    if [ ! -d $output_cell/$annot_module/${line} ]
    then
    mkdir $output_cell/$annot_module/${line}
    fi

    for step in `cat $sumstats_taskfile`;
    do
    sumstats_file=`echo $step | awk '{print $1}'`
    if [ ! -f $sumstats_cell/$sumstats_file ]
    then
    echo "Error: sumstats file not found" > ldsc_logfile.log
    exit 102
    fi
    
    if [ ! -f $output_cell/$annot_module/${line}/$sumstats_file.results ]
    then
    # added structure to run the following in parallel
    echo "python ${ldsc_path}/ldsc.py  --h2 ${sumstats_cell}/${sumstats_file} --ref-ld-chr ${annot_cell}/${line}/${annot_module}/${annot_module}.,${reference_dir}/${baseline_version}_annots/baselineLD.  --frqfile-chr $freq_path/1000G.EUR.QC. --w-ld-chr ${reference_dir}/1000G_Phase3_weights_hm3_no_MHC/weights.hm3_noMHC. --overlap-annot --print-coefficients --print-delete-vals --out $output_cell/$annot_module/${line}/$sumstats_file"
            fi
	done
     done > ${tmpdir}/commandlist_ldsc_h2

# remove the joblog when the file already exists
if [ -f parallel_sclinker.log ]
then
rm parallel_sclinker.log
fi

parallel -N 1 --delay .2 -j 15 --joblog parallel_sclinker.log --resume -a ${tmpdir}/commandlist_ldsc_h2

rm ${tmpdir}/commandlist_ldsc_h2

