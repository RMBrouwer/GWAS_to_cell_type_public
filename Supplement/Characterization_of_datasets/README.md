We performed a HCA database search on 14/4/2025, filtering on studies containing human data (filter “Genus Species” on “Homo sapiens”), containing healthy participants (filter “Donor disease” on “healthy” or “normal”), including tissue samples rather than cell lines or organoids (filter “Sample Type” on “specimens”) and containing data obtained from single cell of single nucleus RNA sequencing (filter “Nucleic Acid Source” on “single cell” or “single nucleus”).     
    
We downloaded the "manifest", listing all the files associated with the selected studies, but not the metadata. To get this, we first created a list of all the unique ids.     
We then webscrape the HCA database, getting the title of the project, the name of the metadata file and subsequently download all the metadata.     
    
cat hca-manifest-c592e40a-161c-5895-870e-ab4341eb8a51.fb56d3e7-526c-51fb-ac03-e8e5fc674759.tsv | awk '{ print $27 }' | sort -u > hca_IDs.txt    
while read line; do found=`cat hca_IDs_and_filename.txt | grep $line`; if [[ ${found} == "" ]]; then python get_metadata_HCA.py -i $line; fi; done < hca_IDs.txt > hca_IDs_and_filenames.txt     
