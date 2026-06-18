genesetfile=$1
inputdir=$2
dataset_id=$3
trait=$4
outputfile=$5
lvl=$6

ct0=`cat ${genesetfile} | head -1 | awk '{for (i=2; i<NF; i++) printf $i " "; print $NF}' `

i=0
for ct in ${ct0}
do
if [ $i == 0 ] 
then
row1=` head -1 ${inputdir}/${dataset_id}/${lvl}/${ct}/${trait}_sumstats.results | tail -1`
echo "$row1" > ${outputfile}
fi
row2=` head -2 ${inputdir}/${dataset_id}/${lvl}/${ct}/${trait}_sumstats.results | tail -1 | cut -f 2- `
echo "$ct	$row2">>  ${outputfile} 
((i += 1))
done 











