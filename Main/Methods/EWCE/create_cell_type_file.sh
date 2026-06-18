inputdir=$1
outputfile=$2
datasetID=$3
lddir=$4

outdir=`dirname $outputfile`
echo $outdir 

if [ ! -d $outdir ]
then
mkdir -p $outdir
fi

for i in `ls ${inputdir}/*.txt`
do
j2=`basename $i .txt`
if [[ ${j2} == "all" ]] 
then 
outall="all"
fi
if [[ ${j2} == "All" ]]
then
outall="All"
fi
done

for i in `ls ${inputdir}/*.txt`
do
j2=`basename $i .txt`
if [[ "${j2}" != "${outall}" ]]
then
echo "${j2} ${lddir}/${j2}/${j2}.,${lddir}/${outall}/${outall}."
fi
done > ${outputfile}

