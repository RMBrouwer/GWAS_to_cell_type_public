# Script to grab all the p-values for each method per level, per GWAS, per cell type
module load 2024
module load R/4.4.2-gfbf-2024a
 
dataset_id=$1
phenolist="AD BD_2024 BMI CAD AD_no_APOE"
dataset_id="1_Allen_MCA_Human_2019"
level="level_2"
cell_types="Astrocyte Endothelial IT L4_IT L5_6_IT_Car3 L5_6_NP L5_ET L6b L6_CT LAMP5 Microglia Oligodendrocyte OPC PAX6 Pericyte PVALB SST VIP VLMC"

echo "trait level cell_type p_EWCE_spec_linear_magma p_EWCE_spec_top10_magma p_EWCE_spec_top10_ldsc p_CELLECT_magma p_CELLECT_ldsc p_FUMA_celltyping p_scDRS p_sclinker p_scGWAS z_scGWAS p_EPIC_common p_EPIC_joint p_cepo"
for pheno in $phenolist
do
for ct in $cell_types
do

# EWCE_spec_top_10_magma
p_ewce_spec_top10_magma=`cat mean_spec_based_methods/ewce_out/magma/spec_top10/${dataset_id}/${level}/${pheno}_spec_top10_magma.gsa.out | grep -w "${ct}" | awk '{ print $7 }' ` 
if [[ "${p_ewce_spec_top10_magma}" == "" ]]
then 
echo "p_ewce_spec_top10_magma missing for celltype ${ct} and trait ${pheno}"
fi

# EWCE_spec_top10_ldsc
z_ewce_spec_top10_ldsc=`cat mean_spec_based_methods/ewce_out/ldsc/spec_top10/baselineLD_v2.1/${dataset_id}/${level}/${pheno}_ldsc_sumstats_cts.cell_type_results.txt | grep -w "${ct}" | awk '{ print $1 }'`
p_ewce_spec_top10_ldsc=`cat mean_spec_based_methods/ewce_out/ldsc/spec_top10/baselineLD_v2.1/${dataset_id}/${level}/${pheno}_ldsc_sumstats_cts.cell_type_results.txt | grep -w "${ct}" | awk '{ print $4 }'`
if [[ ${z_ewce_spec_top10_ldsc} < 0 ]]
then
p_ewce_spec_top10_ldsc=1
fi
if [[ "${p_ewce_spec_top10_ldsc}" == "" ]]
then 
echo "p_ewce_spec_top10_ldsc missing for celltype ${ct} and trait ${pheno}"
fi

# CELLECT_ldsc
p_cellect_ldsc=`cat mean_spec_based_methods/cellect_out/CELLECT-LDSC/results/prioritization.csv | grep ^${pheno}, | grep ${level} | grep ,${ct}, | grep ${dataset_id} | awk -F',' '{ print $6 }' `
z_cellect_ldsc=`cat mean_spec_based_methods/cellect_out/CELLECT-LDSC/results/prioritization.csv | grep ^${pheno}, | grep ${level} | grep ,${ct}, | grep ${dataset_id} | awk -F',' '{ print $4 }' `
if [[ ${z_cellect_ldsc} < 0 ]]
then
p_cellect_ldsc=1
fi
if [[ "${p_cellect_ldsc}" == "" ]]
then 
echo "p_cellect_ldsc missing for celltype ${ct} and trait ${pheno}"
fi

# CELLECT magma
p_cellect_magma=`cat mean_spec_based_methods/cellect_out/CELLECT-MAGMA/results/prioritization.csv| grep ^${pheno}, | grep ${level} | grep ,${ct}, | grep ${dataset_id} | awk -F',' '{ print $6 }' `
if [[ "${p_cellect_magma}" == "" ]]
then
echo "p_cellect_magma missing for celltype ${ct} and trait ${pheno}"
fi

# FUMA celltyping
p_fuma=`cat mean_spec_based_methods/FUMA_celltype_out/${level}/${pheno}/${dataset_id}_magma.gsa.out | grep -w "${ct}"| awk '{ print $7 }'`
if [[ "${p_fuma}" == "" ]]
then
echo "p_fuma missing for celltype ${ct} and trait ${pheno}"
fi

# scGWAS - replacing - for "." in cell type names
ct_scGWAS=${ct/"-"/"."}
z_scGWAS=`cat scGWAS/scGWAS_out/summarized/${pheno}_scRNA_${dataset_id}.${level}.summary.info.txt | grep -w ${ct_scGWAS} | awk '{ print $4 }'`
p_scGWAS=`R --slave -e "1-pnorm(${z_scGWAS})" | awk '{ print $2 }'`
if [[ "${p_scGWAS}" == "" ]]
then
echo "p_scGWAS missing for celltype ${ct} and trait ${pheno}"
fi

if [[ "${ct}" == "L5_6_IT_Car3" ]]
then
ct_ewce_spec_linear_magma="L5/6_IT_Car3"
ct_cepo="L5.6.IT.Car3"
ct_epic="L5.6_IT_Car3"
ct_scDRS="L5/6 IT Car3"
ct_sclinker="L5-6_IT_Car3"
elif [[ "${ct}" == "L5_6_NP" ]]
then
ct_ewce_spec_linear_magma="L5/6_NP"
ct_epic="L5.6_NP"
ct_cepo="L5.6.NP"
ct_scDRS="L5/6 NP"
ct_sclinker="L5-6_NP"
elif [[ "${ct}" == "L4_IT" ]]
then 
ct_scDRS="L4 IT"
ct_cepo="L4.IT"
ct_ewce_spec_linear_magma=${ct}
ct_epic=${ct}
ct_sclinker=${ct}
elif [[ "${ct}" == "L5_ET" ]]
then
ct_scDRS="L5 ET"
ct_cepo="L5.ET"
ct_ewce_spec_linear_magma=${ct}
ct_epic=${ct}
ct_sclinker=${ct}
elif [[ "${ct}" == "L6_CT" ]]
then
ct_scDRS="L6 CT"
ct_cepo="L6.CT"
ct_ewce_spec_linear_magma=${ct}
ct_epic=${ct}
ct_sclinker=${ct}
else

ct_ewce_spec_linear_magma=${ct}
ct_epic=${ct}
ct_cepo=${ct}
ct_scDRS=${ct}
ct_sclinker=${ct}
fi


# scDRS

p_scDRS=`cat scDRS/scDRS_out/${dataset_id}/${level}/${pheno}.scdrs_group.cell_type_${level} | grep -w "^${ct_scDRS}" | awk -F"${ct_scDRS}" '{ print $2}' | awk '{ print $3 }' `
if [[ "${p_scDRS}" == "" ]]
then
echo "p_scDRS missing for celltype ${ct_scDRS} and trait ${pheno}"
fi

# CEPO
z_cepo=`cat cepo/cepo_out/baselineLD_v1.1/results/${dataset_id}/${pheno}_cepo_${dataset_id}.${level}_results.txt | grep -w "^${ct_cepo}" | awk '{ print $10 }'`
if [[ ${z_cepo} > 0 ]]
then
p_cepo=`R --slave -e "1-pnorm(${z_cepo})" | awk '{ print $2 }' `
fi
if [[ ${z_cepo} < 0 ]]
then
p_cepo=1
fi
if [[ "${z_cepo}" == "" ]]
then
p_cepo=NA # this happens also when cepo is run, but the number of cells < 20
fi

# p_EPIC_common`
p_EPIC_common=`cat EPIC/results/${pheno}_plus_${dataset_id}.${level}_enrichment.txt | grep -w "${ct_epic}" | awk '{ print $2 }'` 
if [[ "${p_EPIC_common}" == "" ]]
then
echo "p_EPIC_common missing for celltype ${ct_epic} and trait ${pheno}"
fi

# p_EPIC_joint
p_EPIC_joint=`cat EPIC/results/${pheno}_plus_${dataset_id}.${level}_joint.enrichment.txt | grep -w "${ct_epic}" | awk '{ print $2 }'` 
if [[ "${p_EPIC_joint}" == "" ]]
then
echo "p_EPIC_joint missing for celltype ${ct_epic} and trait ${pheno}"
p_EPIC_joint=NA
fi

# EWCE_spec_linear_magma
p_ewce_spec_linear_magma=`cat mean_spec_based_methods/ewce_out/magma/spec_linear/${dataset_id}/${level}/${pheno}_spec_linear_magma.gsa.out | grep -w "${ct_ewce_spec_linear_magma}" | awk '{ print $7 }' `
if [[ "${p_ewce_spec_linear_magma}" == "" ]]
then
echo "p_ewce_spec_linear_magma missing for celltype ${ct_ewce_spec_linear_magma} and trait ${pheno}"
fi

# sclinker
z_sclinker=`cat sclinker/sclinker_out/baselineLD_v2.1/ABC_Road_BRN/${dataset_id}/${pheno}_sclinker_${dataset_id}.${level}_results.txt | grep -w "${ct_sclinker}" | awk '{ print $10 }'`
p_sclinker=`R --slave -e "1-pnorm(${z_sclinker})" | awk '{ print $2 }'`

if [[ ${z_sclinker} < 0 ]]
then
p_sclinker=1
fi
if [[ "${p_sclinker}" == "" ]]
then
echo "p_sclinker missing for celltype ${ct_sclinker} and trait ${pheno}"
fi


echo ${pheno} ${level} ${ct} ${p_ewce_spec_linear_magma} ${p_ewce_spec_top10_magma} ${p_ewce_spec_top10_ldsc} ${p_cellect_magma} ${p_cellect_ldsc} ${p_fuma} ${p_scDRS} ${p_sclinker} ${p_scGWAS} ${z_scGWAS} ${p_EPIC_common} ${p_EPIC_joint} ${p_cepo}

done
done
  
