inputdir=$1
trait=$2
outputfile=$3

Cells0=`ls ${inputdir}/*.txt`
Cells1=""
for i in $Cells0
do
ct=`basename $i .txt`
if [[ ${ct} != "all" ]]
then
Cells1="${ct} ${Cells1}"
fi
done

i=0
for ct in ${Cells1}
do
if [ $i == 0 ] 
then
row1=` head -1 ${inputdir}/${trait}_sumstats_${ct}.results | tail -1`
echo "$row1" > ${outputfile}
fi
row2=` head -2 ${inputdir}/${trait}_sumstats_${ct}.results | tail -1 | cut -f 2- `
echo "$ct	$row2">>  ${outputfile} 
((i += 1))
done 











