# Script to grab all the p-values for each method per level, per GWAS, per cell type
module load 2024
module load R/4.4.2-gfbf-2024a
 
dataset_id=$1
phenolist="AD BD_2024 BMI CAD"
dataset_id="1_Allen_MCA_Human_2019"
level="level_2"
cell_types="Astrocyte Endothelial IT L4_IT L5_6_IT_Car3 L5_6_NP L5_ET L6b L6_CT LAMP5 Microglia Oligodendrocyte OPC PAX6 Pericyte PVALB SST VIP VLMC"

echo "trait cell_type z_scGWAS"
for pheno in $phenolist
do
for ct in $cell_types
do

# scGWAS - replacing - for "." in cell type names
ct_scGWAS=${ct/"-"/"."}
z_scGWAS=`cat scGWAS/scGWAS_out/summarized/${pheno}_scRNA_${dataset_id}.${level}.summary.info.txt | grep -w ${ct_scGWAS} | awk '{ print $4 }'`
if [[ "${z_scGWAS}" == "" ]]
then
echo "z_scGWAS missing for celltype ${ct} and trait ${pheno}"
fi

echo ${pheno} ${ct} ${z_scGWAS}

done
done
  
