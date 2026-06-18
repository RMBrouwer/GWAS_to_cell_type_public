**Scripts to combine the gene ranking outputs for different methods**

General script:
```
R --no-save < compute_overlap.R --args --dataset_id ${dataset_id} --level ${level}
```
Specific to Q2: The LOO analysis compares level 1 (3 cell types) vs level 1 LOO (3) level 1 of which one cell type is subsetted to level 2 (3) level 2 (X cell types)

The LOO analysis requires separate input files and therefore output structure (and extraction script compute_overlap_resolution1.R vs compute_overlap_resolution2.R) is a bit different from the subsetting which is stored all in one file.
```
for method in FUMA EWCE EPIC sclinker CELLECT Cepo  
do  
R --no-save < compute_overlap_resolution1.R --args --main_id 322_Jorstad2023_DFC_Human_2023_10x --dataset_id_list "322_Jorstad2023_DFC_Human_2023_10x_subclusters","322_Jorstad2023_DFC_Human_2023_10x_no_non-neuronal","322_Jorstad2023_DFC_Human_2023_10x_no_excitatory","322_Jorstad2023_DFC_Human_2023_10x_no_inhibitory" --level "level_1" --method $method R --no-save < compute_overlap_resolution2.R --args --dataset_id 322_Jorstad2023_DFC_Human_2023_10x_subclusters --level_list "level_1_non-neuronal_level_2","level_1_excitatory_level_2","level_1_inhibitory_level_2","level_2" --method $method
done
```
ADDED: gene rankings for level 3
```
for method in FUMA EWCE EPIC sclinker CELLECT Cepo
do
R --no-save < compute_overlap_resolution3.R --args --dataset_id 322_Jorstad2023_DFC_Human_2023_10x_subclusters --level_list "level_1","level_2","level_3" --method $method
done
```
Specific to Q3:
```
for k in {1..10}
do
for j in 20 50 100 200 500 1000
do
R --no-save < compute_overlap.R --args --dataset_id CMC_subset_${k} --level level_1
R --no-save < compute_overlap.R --args --dataset_id CMC_subset_${k}Cr${j} --level level_1
R --no-save < compute_overlap.R --args --dataset_id CMC_subset${k}_Cb${j} --level level_1
done
done
```
```
for k in {21..25}
do
R --no-save < compute_overlap.R --args --dataset_id CMC_subset_${k} --level level_1
done
```
