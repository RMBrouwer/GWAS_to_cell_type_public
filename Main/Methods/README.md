# Scripts to run the GWAS-to-celltype methods   
Some notes:    
-- snakemake files and additional helper scripts where appropriate are stored per method/analysis    
-- Configfiles add added for the analyses used in the paper - examples, not all present I think.     
-- The plain configfile usually runs Q1 - Outcome 1, sometimes a suffix is added to run other datasets (e.g. CMC), or running the LOO/manipulated datasets at different levels (LOO1/LOO2).     
-- Methods call LDSC (some CELLECT version) or MAGMA. LDSC scripts are included but only run in their environment - we have two versions of LDSC here, the original version or the version that was created for the CELLECT pipeline. MAGMA was run using version 1.10    
-- To run snakemake we use a conda environment (see below); within that environment we call other environments that allow us to run a different python version (e.g. 2.7, needed for ldsc). Conda environments called in the snakemake script are detailed at the bottom of this page.  
  
--- METHODS DESCRIPTION ---   
  
**FUMA cell typing**  
  
snakefile: snakefile_FUMA_celltype.smk    
used scripts: compute_sumstat_magma.py    
used json files for the various input data: config_mean_spec_pipeline.json / config_mean_spec_pipeline_N10.json / config_mean_spec_pipeline_resolution_LOO1.json / config_mean_spec_pipeline_resolution_LOO2.json   
  
_Installation notes_  
  
magma version 1.10 was installed following instructions here https://cncr.nl/research/magma    
FUMA preprocessing uses python as installed in the snakemake environment (see below)  
			  
**EWCE**  
  
snakefiles: snakefile_ewce_ldsc.smk and snakefile_ewce_magma.smk      
used scripts: process_ewce.R / process_scrna_ewce.R / post_process_spec_ewce.py / create_cell_type_file.sh / filter_h5ad_protein_coding_anova.py    
used json files for the various input data: config_mean_spec_pipeline.json / config_mean_spec_pipeline_N10.json / config_mean_spec_pipeline_resolution_LOO1.json / config_mean_spec_pipeline_resolution_LOO2.json  
  
_Installation notes_  
  
EWCE uses two conda environments (for details on installed packages in these environments, see below):    
ldsc (standard version of ldsc, installed based on instructions here https://github.com/bulik/LDSC)    
R_with_python - needed to install and run the EWCE pipeline   
  
in R, EWCE was installed using  
```  
> if (!require("BiocManager")){install.packages("BiocManager")}  
BiocManager::install("EWCE")    
> install.packages("anndata")  
> install.packages("argparse")  
```  
  
**CELLECT**  
  
run first    
snakefile: snakefile_cellex.smk    
used scripts: process_cellex.py     
after cellex run cellect    
snakefiles: snakefile_cellect_ldsc.smk snakefile_cellect_magma.smk - these are snakefiles provided by the authors of CELLECT, made minor changes to get it to run on our system  
additionally: the CELLECT pipeline (requires installation)    
used json files for the various input data: config_mean_spec_pipeline.json / config_mean_spec_pipeline_N10.json / config_mean_spec_pipeline_resolution_LOO1.json / config_mean_spec_pipeline_resolution_LOO2.json  
  
_Installation notes_  
  
CELLECT uses a couple of different conda environments (for details on installed packages see below)    
cellex (see below)    
cellectpy27.yml    
cellectpy3.yml    
Installation was difficult, needed manual steps and updates after the system changed - cellect itself calls several environments (the .yml files) which should be created on the spot which turned out to be unstable over time.      
https://github.com/perslab/CELLECT    
https://github.com/perslab/CELLEX  
   
**sclinker**  
  
snakefile: sclinker.smk (sclinker_no_dynamic.smk is a version that does not use dynamic rules - more stable than the origiginal version, sclinker_extra.smk is a version of the script that only reruns the final step, can be used to add GWAS (no need to rerun everything - created because the original script wanted to rerun all, perhaps due to a mistake in the timestamp?     
used scripts: preprocess_sclinker.py / extract_results.sh / clean_bed.sh / geneset_to_bed_sclinker.R / genescores_per_celltype.do / bedgraph_to_annot.py    
additionally, we use ldsc.py (original version of LDSC - env with correct python version required).     
used json files for the various input data    
config_sclinker.json / config_sclinker_CMC_N10.json / config_sclinker_resolution_LOO1.json / config_sclinker_CMC.json / config_sclinker_extra.json / config_sclinker_resolution_LOO2.json  
  
_Installation notes_    
  
Snakemake pipeline was created following instructions on https://github.com/karthikj89/scgenetics and https://github.com/kkdey/GSSG    
Used conda environment: ldsc (standard version of ldsc, installed based on instructions here https://github.com/bulik/LDSC)  
  
**scGWAS**  
  
snakefile: scGWAS.smk    
used scripts: define_sig.R / rename_and_boxcox_scRNA.R / filter_and_compute_mean.py / rename_and_boxcox_GWAS.R     
additonally we use the script scGWAS.jar (installation required)    
used json files for the various input data: config_scGWAS.json / config_scGWAS_CMC_N10.json / config_scGWAS_resolution_LOO1.json / config_scGWAS_resolution_LOO2.json  
  
_Installation notes_  
  
scGWAS itself is a java script obtained from here https://github.com/bsml320/scGWAS. It needs a conda environment to run: java_17     
Pre/post processing was done in R using conda environment R_4.2.1 (details see below).  
  
**scDRS**  
  
snakefile scDRS.smk    
used scripts: process_scrna_scdrs.py and scdrs - requires installation - installed on snellius in ~/.local/bin/scdrs    
used json files for the various input data: config_scDRS.json / config_scDRS_CMC_N10.json / config_scDRS_resolution_LOO1.json / config_scDRS_resolution_LOO2.json  
  
_Installation notes_  
  
scDRS was installed from github https://github.com/martinjzhang/scDRS  
  
**EPIC**  
  
snakefiles:	epic_preprocess.smk (preprocessing of GWAS, needs to be done once, to avoid repetition this is run separately) and epic_main.smk     
used scripts preprocessing: preprocess_{GWAS}.R / EPIC_preprocess_GWAS_part1.R / EPIC_preprocess_GWAS_part2.R    
used scripts main: EPIC_preprocess_scRNA.py / EPIC_gene_level_association_part1.R / EPIC_celltype_enrichment.R / EPIC_rds_to_txt.R / EPIC_joint_rds_to_txt.R    
additionally, we use EPIC_CTG_implementation.R - contains the source code of EPIC, adapted to avoid some errors and for more efficient running on the cluster    
used json files for the various input data (because of the long runtime, there are many separate files)    
config_epic_preprocess.json / config_epic_resolution_LOO1_<number>.json / config_epic_resolution_LOO2_<number>.json / config_epic_split_<number>.json  
  
_Installation notes_  
  
The EPIC R-package was obtained from here: https://github.com/rujinwang/EPIC - the core of the package is an R-file (EPIC_CTG_implementation.R) which is sourced in R - we use conda environment R_4.2.1 to run.  
  
**Cepo**  
  
snakefile cepo.smk    
used scripts: cepo_extract_results.sh / clean_bed.sh / post_process_cepo_top10.py / compute_cepo.R / genelist_continuous_to_bed.R    
additionally, we use make_annot.py and ldsc.py which are the LDSC adapted scripts used in the CELLECT pipeline - env with correct python version required    
used json files: config_cepo_ABA.json   
  
_Installation notes_  
  
Cepo was obtained from here: https://github.com/PYangLab/Cepo and installed in our R_Cepo environment (details see below) using   
```  
remotes::install_version("matrixStats", version = "1.1.0")  
remotes::install_github("PYangLab/Cepo")   
```  
  
## conda environments  
  
**conda list -n snakemake_scRNA**  
packages in environment at /home/brouwer2/.conda/envs/snakemake_scRNA:  
  
\# Name                    Version                   Build  Channel    
_libgcc_mutex             0.1                 conda_forge    conda-forge    
_openmp_mutex             4.5                       2_gnu    conda-forge    
aioeasywebdav             2.4.0              pyha770c72_0    conda-forge    
aiohttp                   3.8.4           py310h1fa729e_0    conda-forge    
aiosignal                 1.3.1              pyhd8ed1ab_0    conda-forge    
amply                     0.1.5              pyhd8ed1ab_0    conda-forge    
anndata                   0.9.1              pyhd8ed1ab_0    conda-forge    
appdirs                   1.4.4              pyh9f0ad1d_0    conda-forge    
async-timeout             4.0.2              pyhd8ed1ab_0    conda-forge    
attmap                    0.13.2             pyhd8ed1ab_0    conda-forge    
attrs                     23.1.0             pyh71513ae_1    conda-forge    
backports                 1.0                pyhd8ed1ab_3    conda-forge    
backports.functools_lru_cache 1.6.4              pyhd8ed1ab_0    conda-forge    
bcrypt                    3.2.2           py310h5764c6d_1    conda-forge    
bedtools                  2.31.0               hf5e1c6e_2    bioconda    
boltons                   23.0.0             pyhd8ed1ab_0    conda-forge    
boto3                     1.26.137           pyhd8ed1ab_0    conda-forge    
botocore                  1.29.137           pyhd8ed1ab_0    conda-forge    
brotli                    1.0.9                h166bdaf_8    conda-forge    
brotli-bin                1.0.9                h166bdaf_8    conda-forge    
brotlipy                  0.7.0           py310h5764c6d_1005    conda-forge    
bzip2                     1.0.8                h7f98852_4    conda-forge    
c-ares                    1.19.0               hd590300_0    conda-forge    
ca-certificates           2023.5.7             hbcca054_0    conda-forge    
cached-property           1.5.2                hd8ed1ab_1    conda-forge    
cached_property           1.5.2              pyha770c72_1    conda-forge    
cachetools                5.3.0              pyhd8ed1ab_0    conda-forge    
certifi                   2023.5.7           pyhd8ed1ab_0    conda-forge    
cffi                      1.15.1          py310h255011f_3    conda-forge    
charset-normalizer        2.1.1              pyhd8ed1ab_0    conda-forge    
coin-or-cbc               2.10.10              h9002f0b_0    conda-forge    
coin-or-cgl               0.60.7               h516709c_0    conda-forge    
coin-or-clp               1.17.8               h1ee7a9c_0    conda-forge    
coin-or-osi               0.108.8              ha2443b9_0    conda-forge    
coin-or-utils             2.11.9               hee58242_0    conda-forge    
coincbc                   2.10.10           0_metapackage    conda-forge    
colorama                  0.4.6              pyhd8ed1ab_0    conda-forge    
conda-package-handling    2.0.2              pyh38be061_0    conda-forge    
conda-package-streaming   0.7.0              pyhd8ed1ab_1    conda-forge    
configargparse            1.5.3              pyhd8ed1ab_0    conda-forge    
connection_pool           0.0.3              pyhd3deb0d_0    conda-forge    
contourpy                 1.0.7           py310hdf3cbec_0    conda-forge    
cryptography              40.0.2          py310h34c0648_0    conda-forge    
cycler                    0.11.0             pyhd8ed1ab_0    conda-forge    
datrie                    0.8.2           py310h5764c6d_6    conda-forge    
defusedxml                0.7.1              pyhd8ed1ab_0    conda-forge    
docutils                  0.20.1          py310hff52083_0    conda-forge    
dpath                     2.1.6              pyha770c72_0    conda-forge    
dropbox                   11.36.0            pyhd8ed1ab_0    conda-forge    
exceptiongroup            1.1.1              pyhd8ed1ab_0    conda-forge    
filechunkio               1.8                        py_2    conda-forge    
filelock                  3.12.0             pyhd8ed1ab_0    conda-forge    
fire                      0.5.0                    pypi_0    pypi    
fmt                       9.1.0                h924138e_0    conda-forge    
fonttools                 4.39.4          py310h2372a71_0    conda-forge    
freetype                  2.12.1               hca18f0e_1    conda-forge    
frozenlist                1.3.3           py310h5764c6d_0    conda-forge    
ftputil                   5.0.4              pyhd8ed1ab_0    conda-forge    
gitdb                     4.0.10             pyhd8ed1ab_0    conda-forge    
gitpython                 3.1.31             pyhd8ed1ab_0    conda-forge    
google-api-core           2.11.0             pyhd8ed1ab_0    conda-forge    
google-api-python-client  2.86.0             pyhd8ed1ab_0    conda-forge    
google-auth               2.18.1             pyh1a96a4e_0    conda-forge    
google-auth-httplib2      0.1.0              pyhd8ed1ab_1    conda-forge    
google-cloud-core         2.3.2              pyhd8ed1ab_0    conda-forge    
google-cloud-storage      2.9.0              pyh1a96a4e_0    conda-forge    
google-crc32c             1.1.2           py310he8fe98e_4    conda-forge    
google-resumable-media    2.5.0              pyhd8ed1ab_0    conda-forge    
googleapis-common-protos  1.57.1             pyhd8ed1ab_0    conda-forge    
grpcio                    1.54.2          py310heca2aa9_2    conda-forge    
h5py                      3.8.0           nompi_py310ha66b2ad_101    conda-forge    
hdf5                      1.14.0          nompi_hb72d44e_103    conda-forge    
httplib2                  0.22.0             pyhd8ed1ab_0    conda-forge    
humanfriendly             10.0            py310hff52083_4    conda-forge    
icu                       72.1                 hcb278e6_0    conda-forge    
idna                      3.4                pyhd8ed1ab_0    conda-forge    
importlib-metadata        6.6.0              pyha770c72_0    conda-forge    
importlib_metadata        6.6.0                hd8ed1ab_0    conda-forge    
importlib_resources       5.12.0             pyhd8ed1ab_0    conda-forge    
iniconfig                 2.0.0              pyhd8ed1ab_0    conda-forge    
jinja2                    3.1.2              pyhd8ed1ab_1    conda-forge    
jmespath                  1.0.1              pyhd8ed1ab_0    conda-forge    
joblib                    1.2.0              pyhd8ed1ab_0    conda-forge    
jsonpatch                 1.32               pyhd8ed1ab_0    conda-forge    
jsonpointer               2.0                        py_0    conda-forge    
jsonschema                4.17.3             pyhd8ed1ab_0    conda-forge    
jupyter_core              5.3.0           py310hff52083_0    conda-forge    
keyutils                  1.6.1                h166bdaf_0    conda-forge    
kiwisolver                1.4.4           py310hbf28c38_1    conda-forge    
krb5                      1.20.1               h81ceb04_0    conda-forge    
lcms2                     2.15                 haa2dc70_1    conda-forge    
ld_impl_linux-64          2.40                 h41732ed_0    conda-forge    
lerc                      4.0.0                h27087fc_0    conda-forge    
libabseil                 20230125.2      cxx17_h59595ed_2    conda-forge    
libaec                    1.0.6                hcb278e6_1    conda-forge    
libarchive                3.6.2                h039dbb9_1    conda-forge    
libblas                   3.9.0           16_linux64_openblas    conda-forge    
libbrotlicommon           1.0.9                h166bdaf_8    conda-forge    
libbrotlidec              1.0.9                h166bdaf_8    conda-forge    
libbrotlienc              1.0.9                h166bdaf_8    conda-forge    
libcblas                  3.9.0           16_linux64_openblas    conda-forge    
libcrc32c                 1.1.2                h9c3ff4c_0    conda-forge    
libcurl                   8.1.0                h409715c_0    conda-forge    
libdeflate                1.18                 h0b41bf4_0    conda-forge    
libedit                   3.1.20191231         he28a2e2_2    conda-forge    
libev                     4.33                 h516909a_1    conda-forge    
libffi                    3.4.2                h7f98852_5    conda-forge    
libgcc-ng                 12.2.0              h65d4601_19    conda-forge    
libgfortran-ng            12.2.0              h69a702a_19    conda-forge    
libgfortran5              12.2.0              h337968e_19    conda-forge    
libgomp                   12.2.0              h65d4601_19    conda-forge    
libgrpc                   1.54.2               hb20ce57_2    conda-forge    
libiconv                  1.17                 h166bdaf_0    conda-forge    
libjpeg-turbo             2.1.5.1              h0b41bf4_0    conda-forge    
liblapack                 3.9.0           16_linux64_openblas    conda-forge    
liblapacke                3.9.0           16_linux64_openblas    conda-forge    
libllvm14                 14.0.6               hcd5def8_2    conda-forge    
libmamba                  1.4.2                hcea66bb_0    conda-forge    
libmambapy                1.4.2           py310h1428755_0    conda-forge    
libnghttp2                1.52.0               h61bc06f_0    conda-forge    
libnsl                    2.0.0                h7f98852_0    conda-forge    
libopenblas               0.3.21          pthreads_h78a6416_3    conda-forge    
libpng                    1.6.39               h753d276_0    conda-forge    
libprotobuf               3.21.12              h3eb15da_0    conda-forge    
libsodium                 1.0.18               h36c2ea0_1    conda-forge    
libsolv                   0.7.23               h3eb15da_0    conda-forge    
libsqlite                 3.42.0               h2797004_0    conda-forge    
libssh2                   1.10.0               hf14f497_3    conda-forge    
libstdcxx-ng              12.2.0              h46fd767_19    conda-forge    
libtiff                   4.5.0                ha587672_6    conda-forge    
libuuid                   2.38.1               h0b41bf4_0    conda-forge    
libwebp-base              1.3.0                h0b41bf4_0    conda-forge    
libxcb                    1.15                 h0b41bf4_0    conda-forge    
libxml2                   2.11.4               h0d562d8_0    conda-forge    
libzlib                   1.2.13               h166bdaf_4    conda-forge    
llvmlite                  0.40.0          py310h1b8f574_0    conda-forge    
logmuse                   0.2.6              pyh8c360ce_0    conda-forge    
lz4-c                     1.9.4                hcb278e6_0    conda-forge    
lzo                       2.10              h516909a_1000    conda-forge    
markdown-it-py            2.2.0              pyhd8ed1ab_0    conda-forge    
markupsafe                2.1.2           py310h1fa729e_0    conda-forge    
matplotlib-base           3.7.1           py310he60537e_0    conda-forge    
mdurl                     0.1.0              pyhd8ed1ab_0    conda-forge    
multidict                 6.0.4           py310h1fa729e_0    conda-forge    
munkres                   1.1.4              pyh9f0ad1d_0    conda-forge    
natsort                   8.3.1              pyhd8ed1ab_0    conda-forge    
nbformat                  5.8.0              pyhd8ed1ab_0    conda-forge    
ncurses                   6.3                  h27087fc_1    conda-forge    
networkx                  3.1                pyhd8ed1ab_0    conda-forge    
numba                     0.57.0          py310h0f6aa51_0    conda-forge    
numpy                     1.24.3          py310ha4c1d20_0    conda-forge    
oauth2client              4.1.3                      py_0    conda-forge    
openjpeg                  2.5.0                hfec8fc6_2    conda-forge    
openssl                   3.1.0                hd590300_3    conda-forge    
packaging                 23.1               pyhd8ed1ab_0    conda-forge    
pandas                    2.0.1           py310h7cbd5c2_1    conda-forge    
paramiko                  3.1.0              pyhd8ed1ab_0    conda-forge    
patsy                     0.5.3              pyhd8ed1ab_0    conda-forge    
peppy                     0.35.5             pyhd8ed1ab_0    conda-forge    
pillow                    9.5.0           py310h582fbeb_1    conda-forge    
pip                       23.1.2             pyhd8ed1ab_0    conda-forge    
pkgutil-resolve-name      1.3.10             pyhd8ed1ab_0    conda-forge    
plac                      1.3.5              pyhd8ed1ab_0    conda-forge    
platformdirs              3.5.1              pyhd8ed1ab_0    conda-forge    
pluggy                    1.0.0              pyhd8ed1ab_5    conda-forge    
ply                       3.11                       py_1    conda-forge    
pooch                     1.7.0              pyha770c72_3    conda-forge    
prettytable               3.7.0              pyhd8ed1ab_0    conda-forge    
protobuf                  4.21.12         py310heca2aa9_0    conda-forge    
psutil                    5.9.5           py310h1fa729e_0    conda-forge    
pthread-stubs             0.4               h36c2ea0_1001    conda-forge    
pulp                      2.7.0           py310hff52083_0    conda-forge    
pyasn1                    0.4.8                      py_0    conda-forge    
pyasn1-modules            0.2.7                      py_0    conda-forge    
pybedtools                0.9.0           py310h2b6aa90_2    bioconda    
pybind11-abi              4                    hd8ed1ab_3    conda-forge    
pycosat                   0.6.4           py310h5764c6d_1    conda-forge    
pycparser                 2.21               pyhd8ed1ab_0    conda-forge    
pygments                  2.15.1             pyhd8ed1ab_0    conda-forge    
pynacl                    1.5.0           py310h5764c6d_2    conda-forge    
pynndescent               0.5.10             pyh1a96a4e_0    conda-forge    
pyopenssl                 23.1.1             pyhd8ed1ab_0    conda-forge    
pyparsing                 3.0.9              pyhd8ed1ab_0    conda-forge    
pyrsistent                0.19.3          py310h1fa729e_0    conda-forge    
pysam                     0.21.0          py310h41dec4a_1    bioconda    
pysftp                    0.2.9                      py_1    conda-forge    
pysocks                   1.7.1              pyha2e5f31_6    conda-forge    
pytest                    7.3.1              pyhd8ed1ab_0    conda-forge    
python                    3.10.11         he550d4f_0_cpython    conda-forge    
python-dateutil           2.8.2              pyhd8ed1ab_0    conda-forge    
python-fastjsonschema     2.16.3             pyhd8ed1ab_0    conda-forge    
python-irodsclient        1.1.8              pyhd8ed1ab_0    conda-forge    
python-tzdata             2023.3             pyhd8ed1ab_0    conda-forge    
python_abi                3.10                    3_cp310    conda-forge    
pytz                      2023.3             pyhd8ed1ab_0    conda-forge    
pyu2f                     0.1.5              pyhd8ed1ab_0    conda-forge    
pyyaml                    6.0             py310h5764c6d_5    conda-forge    
re2                       2023.03.02           h8c504da_0    conda-forge    
readline                  8.2                  h8228510_1    conda-forge    
reproc                    14.2.4               h0b41bf4_0    conda-forge    
reproc-cpp                14.2.4               hcb278e6_0    conda-forge    
requests                  2.29.0             pyhd8ed1ab_0    conda-forge    
reretry                   0.11.8             pyhd8ed1ab_0    conda-forge    
rich                      13.3.5             pyhd8ed1ab_0    conda-forge    
rsa                       4.9                pyhd8ed1ab_0    conda-forge    
ruamel.yaml               0.17.26         py310h2372a71_0    conda-forge    
ruamel.yaml.clib          0.2.7           py310h1fa729e_1    conda-forge    
s3transfer                0.6.1              pyhd8ed1ab_0    conda-forge    
scanpy                    1.9.3              pyhd8ed1ab_0    conda-forge    
scikit-learn              1.2.2           py310h41b6a48_1    conda-forge    
scipy                     1.10.1          py310ha4c1d20_3    conda-forge    
seaborn                   0.12.2               hd8ed1ab_0    conda-forge    
seaborn-base              0.12.2             pyhd8ed1ab_0    conda-forge    
session-info              1.0.0              pyhd8ed1ab_0    conda-forge    
setuptools                67.7.2             pyhd8ed1ab_0    conda-forge    
setuptools-scm            7.1.0              pyhd8ed1ab_0    conda-forge    
six                       1.16.0             pyh6c4a22f_0    conda-forge    
slacker                   0.14.0                     py_0    conda-forge    
smart_open                6.3.0              pyhd8ed1ab_1    conda-forge    
smmap                     3.0.5              pyh44b312d_0    conda-forge    
snakemake-minimal         7.25.4             pyhdfd78af_0    bioconda    
statsmodels               0.14.0          py310h278f3c1_1    conda-forge    
stdlib-list               0.8.0              pyhd8ed1ab_0    conda-forge    
stone                     3.3.1              pyhd8ed1ab_0    conda-forge    
stopit                    1.1.2                      py_0    conda-forge    
tabulate                  0.9.0              pyhd8ed1ab_1    conda-forge    
tbb                       2021.7.0             h924138e_0    conda-forge    
termcolor                 2.3.0                    pypi_0    pypi    
threadpoolctl             3.1.0              pyh8a188c0_0    conda-forge    
throttler                 1.2.1              pyhd8ed1ab_0    conda-forge    
tk                        8.6.12               h27826a3_0    conda-forge    
tomli                     2.0.1              pyhd8ed1ab_0    conda-forge    
toolz                     0.12.0             pyhd8ed1ab_0    conda-forge    
toposort                  1.10               pyhd8ed1ab_0    conda-forge    
tqdm                      4.65.0             pyhd8ed1ab_1    conda-forge    
traitlets                 5.9.0              pyhd8ed1ab_0    conda-forge    
typing-extensions         4.5.0                hd8ed1ab_0    conda-forge    
typing_extensions         4.5.0              pyha770c72_0    conda-forge    
tzdata                    2023c                h71feb2d_0    conda-forge    
ubiquerg                  0.6.2              pyhd8ed1ab_0    conda-forge    
umap-learn                0.5.3           py310hff52083_1    conda-forge    
unicodedata2              15.0.0          py310h5764c6d_0    conda-forge    
uritemplate               4.1.1              pyhd8ed1ab_0    conda-forge    
urllib3                   1.26.15            pyhd8ed1ab_0    conda-forge    
veracitools               0.1.3                      py_0    conda-forge    
wcwidth                   0.2.6              pyhd8ed1ab_0    conda-forge    
wheel                     0.40.0             pyhd8ed1ab_0    conda-forge    
wrapt                     1.15.0          py310h1fa729e_0    conda-forge    
xorg-libxau               1.0.11               hd590300_0    conda-forge    
xorg-libxdmcp             1.1.3                h7f98852_0    conda-forge    
xz                        5.2.6                h166bdaf_0    conda-forge    
yaml                      0.2.5                h7f98852_2    conda-forge    
yaml-cpp                  0.7.0                h27087fc_2    conda-forge    
yarl                      1.9.1           py310h2372a71_0    conda-forge    
yte                       1.5.1              pyha770c72_2    conda-forge    
zipp                      3.15.0             pyhd8ed1ab_0    conda-forge    
zlib                      1.2.13               h166bdaf_4    conda-forge    
zstandard                 0.19.0          py310hdeb6495_1    conda-forge    
zstd                      1.5.2                h3eb15da_6    conda-forge    
    
    
**conda list -n R_with_python**    
packages in environment at /home/brouwer2/.conda/envs/R_with_python:    
    
\# Name                    Version                   Build  Channel    
_libgcc_mutex             0.1                 conda_forge    conda-forge    
_openmp_mutex             4.5                       2_gnu    conda-forge    
_r-mutex                  1.0.1               anacondar_1    conda-forge    
anndata                   0.10.3             pyhd8ed1ab_0    conda-forge    
array-api-compat          1.4                pyhd8ed1ab_0    conda-forge    
binutils_impl_linux-64    2.40                 hf600244_0    conda-forge    
bwidget                   1.9.14               ha770c72_1    conda-forge    
bzip2                     1.0.8                h7f98852_4    conda-forge    
c-ares                    1.19.1               hd590300_0    conda-forge    
ca-certificates           2023.11.17           hbcca054_0    conda-forge    
cached-property           1.5.2                hd8ed1ab_1    conda-forge    
cached_property           1.5.2              pyha770c72_1    conda-forge    
cairo                     1.16.0            ha61ee94_1014    conda-forge    
curl                      7.86.0               h2283fc2_1    conda-forge  
exceptiongroup            1.2.0              pyhd8ed1ab_0    conda-forge  
expat                     2.5.0                hcb278e6_1    conda-forge  
font-ttf-dejavu-sans-mono 2.37                 hab24e00_0    conda-forge  
font-ttf-inconsolata      3.000                h77eed37_0    conda-forge  
font-ttf-source-code-pro  2.038                h77eed37_0    conda-forge  
font-ttf-ubuntu           0.83                 hab24e00_0    conda-forge  
fontconfig                2.14.2               h14ed4e7_0    conda-forge  
fonts-conda-ecosystem     1                             0    conda-forge  
fonts-conda-forge         1                             0    conda-forge  
freetype                  2.12.1               hca18f0e_1    conda-forge  
fribidi                   1.0.10               h36c2ea0_0    conda-forge  
gcc_impl_linux-64         13.1.0               hc4be1a9_0    conda-forge  
gettext                   0.21.1               h27087fc_0    conda-forge  
gfortran_impl_linux-64    13.1.0               hd511a9b_0    conda-forge  
graphite2                 1.3.13            h58526e2_1001    conda-forge  
gsl                       2.7                  he838d99_0    conda-forge  
gxx_impl_linux-64         13.1.0               hc4be1a9_0    conda-forge  
h5py                      3.7.0           nompi_py39h817c9c5_102    conda-forge  
harfbuzz                  6.0.0                h8e241bc_0    conda-forge  
hdf5                      1.12.2          nompi_h4df4325_100    conda-forge  
icu                       70.1                 h27087fc_0    conda-forge  
jpeg                      9e                   h0b41bf4_3    conda-forge  
kernel-headers_linux-64   2.6.32              he073ed8_15    conda-forge  
keyutils                  1.6.1                h166bdaf_0    conda-forge  
krb5                      1.19.3               h08a2579_0    conda-forge  
ld_impl_linux-64          2.40                 h41732ed_0    conda-forge  
lerc                      4.0.0                h27087fc_0    conda-forge  
libblas                   3.9.0           17_linux64_openblas    conda-forge  
libcblas                  3.9.0           17_linux64_openblas    conda-forge  
libcurl                   7.86.0               h2283fc2_1    conda-forge  
libdeflate                1.14                 h166bdaf_0    conda-forge  
libedit                   3.1.20191231         he28a2e2_2    conda-forge  
libev                     4.33                 h516909a_1    conda-forge  
libexpat                  2.5.0                hcb278e6_1    conda-forge  
libffi                    3.4.2                h7f98852_5    conda-forge  
libgcc-devel_linux-64     13.1.0               he3cc6c4_0    conda-forge  
libgcc-ng                 13.1.0               he5830b7_0    conda-forge  
libgfortran-ng            13.1.0               h69a702a_0    conda-forge  
libgfortran5              13.1.0               h15d22d2_0    conda-forge  
libglib                   2.74.1               h7a41b64_0    conda-forge  
libgomp                   13.1.0               he5830b7_0    conda-forge  
libiconv                  1.17                 h166bdaf_0    conda-forge  
liblapack                 3.9.0           17_linux64_openblas    conda-forge  
libnghttp2                1.52.0               h61bc06f_0    conda-forge  
libnsl                    2.0.1                hd590300_0    conda-forge  
libopenblas               0.3.23          pthreads_h80387f5_0    conda-forge  
libpng                    1.6.39               h753d276_0    conda-forge  
libsanitizer              13.1.0               hfd8a6a1_0    conda-forge  
libsqlite                 3.44.2               h2797004_0    conda-forge  
libssh2                   1.11.0               h0841786_0    conda-forge  
libstdcxx-devel_linux-64  13.1.0               he3cc6c4_0    conda-forge  
libstdcxx-ng              13.1.0               hfd8a6a1_0    conda-forge  
libtiff                   4.4.0                h82bc61c_5    conda-forge  
libuuid                   2.38.1               h0b41bf4_0    conda-forge  
libwebp-base              1.3.0                h0b41bf4_0    conda-forge  
libxcb                    1.13              h7f98852_1004    conda-forge  
libxml2                   2.10.3               hca2bb57_4    conda-forge  
libzlib                   1.2.13               hd590300_5    conda-forge  
make                      4.3                  hd18ef5c_1    conda-forge  
natsort                   8.4.0              pyhd8ed1ab_0    conda-forge  
ncurses                   6.4                  hcb278e6_0    conda-forge  
numpy                     1.26.2           py39h474f0d3_0    conda-forge  
openssl                   3.2.0                hd590300_1    conda-forge  
packaging                 23.2               pyhd8ed1ab_0    conda-forge  
pandas                    2.1.4            py39hddac248_0    conda-forge  
pango                     1.50.14              hd33c08f_0    conda-forge  
pcre2                     10.37                hc3806b6_1    conda-forge  
pip                       23.3.1             pyhd8ed1ab_0    conda-forge  
pixman                    0.40.0               h36c2ea0_0    conda-forge  
pkg-config                0.29.2            h36c2ea0_1008    conda-forge  
pthread-stubs             0.4               h36c2ea0_1001    conda-forge  
python                    3.9.18          h0755675_0_cpython    conda-forge  
python-dateutil           2.8.2              pyhd8ed1ab_0    conda-forge  
python-tzdata             2023.3             pyhd8ed1ab_0    conda-forge  
python_abi                3.9                      4_cp39    conda-forge  
pytz                      2023.3.post1       pyhd8ed1ab_0    conda-forge  
r-base                    4.2.1                h7880091_2    conda-forge  
readline                  8.2                  h8228510_1    conda-forge  
scipy                     1.11.4           py39h474f0d3_0    conda-forge  
sed                       4.8                  he412f7d_0    conda-forge  
setuptools                68.2.2             pyhd8ed1ab_0    conda-forge  
six                       1.16.0             pyh6c4a22f_0    conda-forge  
sysroot_linux-64          2.12                he073ed8_15    conda-forge  
tk                        8.6.12               h27826a3_0    conda-forge  
tktable                   2.10                 hb7b940f_3    conda-forge  
tzdata                    2023c                h71feb2d_0    conda-forge  
wheel                     0.42.0             pyhd8ed1ab_0    conda-forge  
xorg-kbproto              1.0.7             h7f98852_1002    conda-forge  
xorg-libice               1.0.10               h7f98852_0    conda-forge  
xorg-libsm                1.2.3             hd9c2040_1000    conda-forge  
xorg-libx11               1.8.4                h0b41bf4_0    conda-forge  
xorg-libxau               1.0.11               hd590300_0    conda-forge  
xorg-libxdmcp             1.1.3                h7f98852_0    conda-forge  
xorg-libxext              1.3.4                h0b41bf4_2    conda-forge  
xorg-libxrender           0.9.10            h7f98852_1003    conda-forge  
xorg-libxt                1.3.0                hd590300_0    conda-forge  
xorg-renderproto          0.11.1            h7f98852_1002    conda-forge  
xorg-xextproto            7.3.0             h0b41bf4_1003    conda-forge  
xorg-xproto               7.0.31            h7f98852_1007    conda-forge  
xz                        5.2.6                h166bdaf_0    conda-forge  
zlib                      1.2.13               hd590300_5    conda-forge  
zstd                      1.5.2                h3eb15da_6    conda-forge  
  
  
**conda list -n ldsc**  
packages in environment at /home/brouwer2/.conda/envs/ldsc:  
  
\# Name                    Version                   Build  Channel  
_libgcc_mutex             0.1                 conda_forge    conda-forge  
_openmp_mutex             4.5                       2_gnu    conda-forge  
bedtools                  2.31.0               h468198e_1    bioconda  
bitarray                  0.8.3           py27h14c3975_1000    conda-forge  
bzip2                     1.0.8                h7f98852_4    conda-forge  
ca-certificates           2023.5.7             hbcca054_0    conda-forge  
certifi                   2019.11.28       py27h8c360ce_1    conda-forge  
curl                      7.71.1               he644dc0_3    conda-forge  
krb5                      1.17.2               h926e7f8_0    conda-forge  
ld_impl_linux-64          2.40                 h41732ed_0    conda-forge  
libblas                   3.9.0           16_linux64_openblas    conda-forge  
libcblas                  3.9.0           16_linux64_openblas    conda-forge  
libcurl                   7.71.1               hcdd3856_3    conda-forge  
libdeflate                1.0                  h14c3975_1    bioconda  
libedit                   3.1.20191231         he28a2e2_2    conda-forge  
libffi                    3.2.1             he1b5a44_1007    conda-forge  
libgcc-ng                 12.2.0              h65d4601_19    conda-forge  
libgfortran-ng            12.2.0              h69a702a_19    conda-forge  
libgfortran5              12.2.0              h337968e_19    conda-forge  
libgomp                   12.2.0              h65d4601_19    conda-forge  
liblapack                 3.9.0           16_linux64_openblas    conda-forge  
libopenblas               0.3.21          pthreads_h78a6416_3    conda-forge  
libsqlite                 3.41.2               h2797004_1    conda-forge  
libssh2                   1.10.0               haa6b8db_3    conda-forge  
libstdcxx-ng              12.2.0              h46fd767_19    conda-forge  
libzlib                   1.2.13               h166bdaf_4    conda-forge  
ncurses                   6.3                  h27087fc_1    conda-forge  
nose                      1.3.7           py27h8c360ce_1004    conda-forge  
numpy                     1.16.0                   pypi_0    pypi  
openssl                   1.1.1t               h0b41bf4_0    conda-forge  
pandas                    0.20.0                   pypi_0    pypi  
pip                       20.1.1             pyh9f0ad1d_0    conda-forge  
pybedtools                0.7.10           py27ha92aebf_3    bioconda  
pysam                     0.15.3           py27hda2845c_1    bioconda  
python                    2.7.15          h5a48372_1011_cpython    conda-forge  
python-dateutil           2.8.1                      py_0    conda-forge  
python_abi                2.7                    1_cp27mu    conda-forge  
pytz                      2020.1             pyh9f0ad1d_0    conda-forge  
readline                  8.2                  h8228510_1    conda-forge  
scipy                     0.18.0                   pypi_0    pypi  
setuptools                44.0.0                   py27_0    conda-forge  
six                       1.16.0             pyh6c4a22f_0    conda-forge  
sqlite                    3.41.2               h2c6b66d_1    conda-forge  
tk                        8.6.12               h27826a3_0    conda-forge  
wheel                     0.37.1             pyhd8ed1ab_0    conda-forge  
xz                        5.2.6                h166bdaf_0    conda-forge  
zlib                      1.2.13               h166bdaf_4    conda-forge  
  
**conda list -n cellex**  
packages in environment at /home/brouwer2/.conda/envs/cellex:  
  
\# Name                    Version                   Build  Channel  
_libgcc_mutex             0.1                 conda_forge    conda-forge  
_openmp_mutex             4.5                       2_gnu    conda-forge  
adjusttext                0.8                      pypi_0    pypi  
anndata                   0.10.3             pyhd8ed1ab_0    conda-forge  
array-api-compat          1.4                pyhd8ed1ab_0    conda-forge  
brotli                    1.1.0                hd590300_1    conda-forge  
brotli-bin                1.1.0                hd590300_1    conda-forge  
bzip2                     1.0.8                hd590300_5    conda-forge  
c-ares                    1.24.0               hd590300_0    conda-forge  
ca-certificates           2023.11.17           hbcca054_0    conda-forge  
cached-property           1.5.2                hd8ed1ab_1    conda-forge  
cached_property           1.5.2              pyha770c72_1    conda-forge  
cellex                    1.2.2                     dev_0    <develop>  
certifi                   2023.11.17         pyhd8ed1ab_0    conda-forge  
click                     8.1.7                    pypi_0    pypi  
colorama                  0.4.6              pyhd8ed1ab_0    conda-forge  
contourpy                 1.2.0            py39h7633fee_0    conda-forge  
cycler                    0.12.1             pyhd8ed1ab_0    conda-forge  
exceptiongroup            1.2.0              pyhd8ed1ab_0    conda-forge  
fonttools                 4.47.0           py39hd1e30aa_0    conda-forge  
freetype                  2.12.1               h267a509_2    conda-forge  
get-annotations           0.1.2              pyhd8ed1ab_0    conda-forge  
h5py                      3.10.0          nompi_py39h2c511df_101    conda-forge  
hdf5                      1.14.3          nompi_h4f84152_100    conda-forge  
icu                       73.2                 h59595ed_0    conda-forge  
importlib-resources       6.1.1              pyhd8ed1ab_0    conda-forge  
importlib_resources       6.1.1              pyhd8ed1ab_0    conda-forge  
joblib                    1.3.2              pyhd8ed1ab_0    conda-forge  
keyutils                  1.6.1                h166bdaf_0    conda-forge  
kiwisolver                1.4.5            py39h7633fee_1    conda-forge  
krb5                      1.21.2               h659d440_0    conda-forge  
lcms2                     2.16                 hb7c19ff_0    conda-forge  
ld_impl_linux-64          2.40                 h41732ed_0    conda-forge  
lerc                      4.0.0                h27087fc_0    conda-forge  
libaec                    1.1.2                h59595ed_1    conda-forge  
libblas                   3.9.0           20_linux64_openblas    conda-forge  
libbrotlicommon           1.1.0                hd590300_1    conda-forge  
libbrotlidec              1.1.0                hd590300_1    conda-forge  
libbrotlienc              1.1.0                hd590300_1    conda-forge  
libcblas                  3.9.0           20_linux64_openblas    conda-forge  
libcurl                   8.5.0                hca28451_0    conda-forge  
libdeflate                1.19                 hd590300_0    conda-forge  
libedit                   3.1.20191231         he28a2e2_2    conda-forge  
libev                     4.33                 hd590300_2    conda-forge  
libffi                    3.4.2                h7f98852_5    conda-forge  
libgcc-ng                 13.2.0               h807b86a_3    conda-forge  
libgfortran-ng            13.2.0               h69a702a_3    conda-forge  
libgfortran5              13.2.0               ha4646dd_3    conda-forge  
libgomp                   13.2.0               h807b86a_3    conda-forge  
libhwloc                  2.9.3           default_h554bfaf_1009    conda-forge  
libiconv                  1.17                 hd590300_2    conda-forge  
libjpeg-turbo             3.0.0                hd590300_1    conda-forge  
liblapack                 3.9.0           20_linux64_openblas    conda-forge  
libllvm14                 14.0.6               hcd5def8_4    conda-forge  
libnghttp2                1.58.0               h47da74e_1    conda-forge  
libnsl                    2.0.1                hd590300_0    conda-forge  
libopenblas               0.3.25          pthreads_h413a1c8_0    conda-forge  
libpng                    1.6.39               h753d276_0    conda-forge  
libsqlite                 3.44.2               h2797004_0    conda-forge  
libssh2                   1.11.0               h0841786_0    conda-forge  
libstdcxx-ng              13.2.0               h7e041cc_3    conda-forge  
libtiff                   4.6.0                ha9c0a0a_2    conda-forge  
libuuid                   2.38.1               h0b41bf4_0    conda-forge  
libwebp-base              1.3.2                hd590300_0    conda-forge  
libxcb                    1.15                 h0b41bf4_0    conda-forge  
libxml2                   2.11.6               h232c23b_0    conda-forge  
libzlib                   1.2.13               hd590300_5    conda-forge  
llvmlite                  0.41.1                   pypi_0    pypi  
loompy                    3.0.7                    pypi_0    pypi  
matplotlib-base           3.8.2            py39he9076e7_0    conda-forge  
mizani                    0.9.3                    pypi_0    pypi  
munkres                   1.1.4              pyh9f0ad1d_0    conda-forge  
natsort                   8.4.0              pyhd8ed1ab_0    conda-forge  
ncurses                   6.4                  h59595ed_2    conda-forge  
networkx                  3.2.1              pyhd8ed1ab_0    conda-forge  
numba                     0.58.1           py39h615d6bd_0    conda-forge  
numpy                     1.26.2           py39h474f0d3_0    conda-forge  
numpy-groupies            0.10.2                   pypi_0    pypi  
openjpeg                  2.5.0                h488ebb8_3    conda-forge  
openssl                   3.2.0                hd590300_1    conda-forge  
packaging                 23.2               pyhd8ed1ab_0    conda-forge  
pandas                    2.1.4            py39hddac248_0    conda-forge  
patsy                     0.5.4              pyhd8ed1ab_0    conda-forge  
pillow                    10.1.0           py39had0adad_0    conda-forge  
pip                       23.3.2             pyhd8ed1ab_0    conda-forge  
plotnine                  0.12.4                   pypi_0    pypi  
pthread-stubs             0.4               h36c2ea0_1001    conda-forge  
pynndescent               0.5.11             pyhca7485f_0    conda-forge  
pyparsing                 3.1.1              pyhd8ed1ab_0    conda-forge  
python                    3.9.18          h0755675_0_cpython    conda-forge  
python-dateutil           2.8.2              pyhd8ed1ab_0    conda-forge  
python-tzdata             2023.3             pyhd8ed1ab_0    conda-forge  
python_abi                3.9                      4_cp39    conda-forge  
pytz                      2023.3.post1       pyhd8ed1ab_0    conda-forge  
readline                  8.2                  h8228510_1    conda-forge  
scanpy                    1.9.6              pyhd8ed1ab_1    conda-forge  
scikit-learn              1.3.2            py39ha22ef79_2    conda-forge  
scipy                     1.11.4           py39h474f0d3_0    conda-forge  
seaborn                   0.12.2               hd8ed1ab_0    conda-forge  
seaborn-base              0.12.2             pyhd8ed1ab_0    conda-forge  
session-info              1.0.0              pyhd8ed1ab_0    conda-forge  
setuptools                68.2.2             pyhd8ed1ab_0    conda-forge  
setuptools-scm            8.0.4                    pypi_0    pypi  
six                       1.16.0             pyh6c4a22f_0    conda-forge  
statsmodels               0.14.1           py39h44dd56e_0    conda-forge  
stdlib-list               0.8.0              pyhd8ed1ab_0    conda-forge  
tbb                       2021.11.0            h00ab1b0_0    conda-forge  
threadpoolctl             3.2.0              pyha21a80b_0    conda-forge  
tk                        8.6.13          noxft_h4845f30_101    conda-forge  
tomli                     2.0.1                    pypi_0    pypi  
tqdm                      4.66.1             pyhd8ed1ab_0    conda-forge  
typing_extensions         4.9.0              pyha770c72_0    conda-forge  
tzdata                    2023c                h71feb2d_0    conda-forge  
umap-learn                0.5.5            py39hf3d152e_0    conda-forge  
unicodedata2              15.1.0           py39hd1e30aa_0    conda-forge  
wheel                     0.42.0             pyhd8ed1ab_0    conda-forge  
xorg-libxau               1.0.11               hd590300_0    conda-forge  
xorg-libxdmcp             1.1.3                h7f98852_0    conda-forge  
xz                        5.2.6                h166bdaf_0    conda-forge  
zipp                      3.17.0             pyhd8ed1ab_0    conda-forge  
zstd                      1.5.5                hfc55251_0    conda-forge  
  
**cat /home/brouwer2/sources/conda_envs/CELLECT/envs/cellectpy27.yml**  
name: cellectpy27 \# ONLY USED FOR LDSC  
channels:  
  - anaconda  
  - defaults  
  - conda-forge  
  - bioconda  
dependencies:  
  - python=2.7  
  - bitarray=0.8  
  - numpy=1.12  
  - pandas=0.20  
  - scipy  
  
**cat /home/brouwer2/sources/conda_envs/CELLECT/envs/cellectpy3.yml**  
  
name: cellectpy3 \# USED FOR EVERYTHING PYTHON EXCEPT LDSC.PY  
channels:  
  - conda-forge  
  - anaconda  
  - defaults  
  - bioconda  
dependencies:  
  - python=3.6  
  - pybedtools=0.8.1 # has bedtools (and htslib?) as dependency  
  - pandas=0.24.2  
  - numpy=1.16.3  
  - bedops=2.4.37  
  - statsmodels=0.11.1  
  
**conda list -n java_17**    
packages in environment at /home/brouwer2/.conda/envs/java_17:  
  
\# Name                    Version                   Build  Channel  
_libgcc_mutex             0.1                 conda_forge    conda-forge  
_openmp_mutex             4.5                       2_gnu    conda-forge  
c-ares                    1.19.1               hd590300_0    conda-forge  
ca-certificates           2023.7.22            hbcca054_0    conda-forge  
curl                      8.2.0                hca28451_0    conda-forge  
graalpy                   23.0.0          0_graalvm_native    conda-forge  
graalpy-graalvm           23.0.0               h4d560db_0    conda-forge  
keyutils                  1.6.1                h166bdaf_0    conda-forge  
krb5                      1.21.1               h659d440_0    conda-forge  
libcurl                   8.2.0                hca28451_0    conda-forge  
libedit                   3.1.20191231         he28a2e2_2    conda-forge  
libev                     4.33                 h516909a_1    conda-forge  
libgcc-ng                 13.1.0               he5830b7_0    conda-forge  
libgomp                   13.1.0               he5830b7_0    conda-forge  
libnghttp2                1.52.0               h61bc06f_0    conda-forge  
libssh2                   1.11.0               h0841786_0    conda-forge  
libstdcxx-ng              13.1.0               hfd8a6a1_0    conda-forge  
libzlib                   1.2.13               hd590300_5    conda-forge  
ncurses                   6.4                  hcb278e6_0    conda-forge  
openjdk                   17.0.7.4        0_graalvm230b10    conda-forge  
openssl                   3.1.1                hd590300_1    conda-forge  
patch                     2.7.6             h7f98852_1002    conda-forge  
python_abi                3.10            3_graalpy230_310_native    conda-forge  
zstd                      1.5.2                hfc55251_7    conda-forge  
  
**conda list -n R_4.2.1**    
packages in environment at /home/brouwer2/.conda/envs/R_4.2.1:  
  
\# Name                    Version                   Build  Channel  
_libgcc_mutex             0.1                 conda_forge    conda-forge  
_openmp_mutex             4.5                       2_gnu    conda-forge  
_r-mutex                  1.0.1               anacondar_1    conda-forge  
binutils_impl_linux-64    2.40                 hf600244_0    conda-forge  
bwidget                   1.9.14               ha770c72_1    conda-forge  
bzip2                     1.0.8                h7f98852_4    conda-forge  
c-ares                    1.19.1               hd590300_0    conda-forge  
ca-certificates           2023.7.22            hbcca054_0    conda-forge  
cairo                     1.16.0            ha61ee94_1014    conda-forge  
curl                      7.86.0               h2283fc2_1    conda-forge  
expat                     2.5.0                hcb278e6_1    conda-forge  
font-ttf-dejavu-sans-mono 2.37                 hab24e00_0    conda-forge  
font-ttf-inconsolata      3.000                h77eed37_0    conda-forge  
font-ttf-source-code-pro  2.038                h77eed37_0    conda-forge  
font-ttf-ubuntu           0.83                 hab24e00_0    conda-forge  
fontconfig                2.14.2               h14ed4e7_0    conda-forge  
fonts-conda-ecosystem     1                             0    conda-forge  
fonts-conda-forge         1                             0    conda-forge  
freetype                  2.12.1               hca18f0e_1    conda-forge  
fribidi                   1.0.10               h36c2ea0_0    conda-forge  
gcc_impl_linux-64         13.1.0               hc4be1a9_0    conda-forge  
gettext                   0.21.1               h27087fc_0    conda-forge  
gfortran_impl_linux-64    13.1.0               hd511a9b_0    conda-forge  
graphite2                 1.3.13            h58526e2_1001    conda-forge  
gsl                       2.7                  he838d99_0    conda-forge  
gxx_impl_linux-64         13.1.0               hc4be1a9_0    conda-forge  
harfbuzz                  6.0.0                h8e241bc_0    conda-forge  
icu                       70.1                 h27087fc_0    conda-forge  
jpeg                      9e                   h0b41bf4_3    conda-forge  
kernel-headers_linux-64   2.6.32              he073ed8_15    conda-forge  
keyutils                  1.6.1                h166bdaf_0    conda-forge  
krb5                      1.19.3               h08a2579_0    conda-forge  
ld_impl_linux-64          2.40                 h41732ed_0    conda-forge  
lerc                      4.0.0                h27087fc_0    conda-forge  
libblas                   3.9.0           17_linux64_openblas    conda-forge  
libcblas                  3.9.0           17_linux64_openblas    conda-forge  
libcurl                   7.86.0               h2283fc2_1    conda-forge  
libdeflate                1.14                 h166bdaf_0    conda-forge  
libedit                   3.1.20191231         he28a2e2_2    conda-forge  
libev                     4.33                 h516909a_1    conda-forge  
libexpat                  2.5.0                hcb278e6_1    conda-forge  
libffi                    3.4.2                h7f98852_5    conda-forge  
libgcc-devel_linux-64     13.1.0               he3cc6c4_0    conda-forge  
libgcc-ng                 13.1.0               he5830b7_0    conda-forge  
libgfortran-ng            13.1.0               h69a702a_0    conda-forge  
libgfortran5              13.1.0               h15d22d2_0    conda-forge  
libglib                   2.74.1               h7a41b64_0    conda-forge  
libgomp                   13.1.0               he5830b7_0    conda-forge  
libiconv                  1.17                 h166bdaf_0    conda-forge  
liblapack                 3.9.0           17_linux64_openblas    conda-forge  
libnghttp2                1.52.0               h61bc06f_0    conda-forge  
libopenblas               0.3.23          pthreads_h80387f5_0    conda-forge  
libpng                    1.6.39               h753d276_0    conda-forge  
libsanitizer              13.1.0               hfd8a6a1_0    conda-forge  
libssh2                   1.11.0               h0841786_0    conda-forge  
libstdcxx-devel_linux-64  13.1.0               he3cc6c4_0    conda-forge  
libstdcxx-ng              13.1.0               hfd8a6a1_0    conda-forge  
libtiff                   4.4.0                h82bc61c_5    conda-forge  
libuuid                   2.38.1               h0b41bf4_0    conda-forge  
libwebp-base              1.3.0                h0b41bf4_0    conda-forge  
libxcb                    1.13              h7f98852_1004    conda-forge  
libxml2                   2.10.3               hca2bb57_4    conda-forge  
libzlib                   1.2.13               hd590300_5    conda-forge  
make                      4.3                  hd18ef5c_1    conda-forge  
ncurses                   6.4                  hcb278e6_0    conda-forge  
openssl                   3.1.1                hd590300_1    conda-forge  
pango                     1.50.14              hd33c08f_0    conda-forge  
pcre2                     10.37                hc3806b6_1    conda-forge  
pixman                    0.40.0               h36c2ea0_0    conda-forge  
pkg-config                0.29.2            h36c2ea0_1008    conda-forge  
pthread-stubs             0.4               h36c2ea0_1001    conda-forge  
r-base                    4.2.1                h7880091_2    conda-forge  
readline                  8.2                  h8228510_1    conda-forge  
sed                       4.8                  he412f7d_0    conda-forge  
sysroot_linux-64          2.12                he073ed8_15    conda-forge  
tk                        8.6.12               h27826a3_0    conda-forge  
tktable                   2.10                 hb7b940f_3    conda-forge  
xorg-kbproto              1.0.7             h7f98852_1002    conda-forge  
xorg-libice               1.0.10               h7f98852_0    conda-forge  
xorg-libsm                1.2.3             hd9c2040_1000    conda-forge  
xorg-libx11               1.8.4                h0b41bf4_0    conda-forge  
xorg-libxau               1.0.11               hd590300_0    conda-forge  
xorg-libxdmcp             1.1.3                h7f98852_0    conda-forge  
xorg-libxext              1.3.4                h0b41bf4_2    conda-forge  
xorg-libxrender           0.9.10            h7f98852_1003    conda-forge  
xorg-libxt                1.3.0                hd590300_0    conda-forge  
xorg-renderproto          0.11.1            h7f98852_1002    conda-forge  
xorg-xextproto            7.3.0             h0b41bf4_1003    conda-forge  
xorg-xproto               7.0.31            h7f98852_1007    conda-forge  
xz                        5.2.6                h166bdaf_0    conda-forge  
zlib                      1.2.13               hd590300_5    conda-forge  
zstd                      1.5.2                h3eb15da_6    conda-forge  
  
  
**conda list -n R_CEPO**    
packages in environment at /home/brouwer2/.conda/envs/R_CEPO:  
  
\# Name                    Version                   Build  Channel  
_libgcc_mutex             0.1                 conda_forge    conda-forge  
_openmp_mutex             4.5                       2_gnu    conda-forge  
_r-mutex                  1.0.1               anacondar_1    conda-forge  
anndata                   0.10.3             pyhd8ed1ab_0    conda-forge  
array-api-compat          1.4                pyhd8ed1ab_0    conda-forge  
binutils_impl_linux-64    2.40                 hf600244_0    conda-forge  
bwidget                   1.9.14               ha770c72_1    conda-forge  
bzip2                     1.0.8                h7f98852_4    conda-forge  
c-ares                    1.19.1               hd590300_0    conda-forge  
ca-certificates           2023.11.17           hbcca054_0    conda-forge  
cached-property           1.5.2                hd8ed1ab_1    conda-forge  
cached_property           1.5.2              pyha770c72_1    conda-forge  
cairo                     1.16.0            ha61ee94_1014    conda-forge  
curl                      7.86.0               h2283fc2_1    conda-forge  
exceptiongroup            1.2.0              pyhd8ed1ab_0    conda-forge  
expat                     2.5.0                hcb278e6_1    conda-forge  
font-ttf-dejavu-sans-mono 2.37                 hab24e00_0    conda-forge  
font-ttf-inconsolata      3.000                h77eed37_0    conda-forge  
font-ttf-source-code-pro  2.038                h77eed37_0    conda-forge  
font-ttf-ubuntu           0.83                 hab24e00_0    conda-forge  
fontconfig                2.14.2               h14ed4e7_0    conda-forge  
fonts-conda-ecosystem     1                             0    conda-forge  
fonts-conda-forge         1                             0    conda-forge  
freetype                  2.12.1               hca18f0e_1    conda-forge  
fribidi                   1.0.10               h36c2ea0_0    conda-forge  
gcc_impl_linux-64         13.1.0               hc4be1a9_0    conda-forge  
gettext                   0.21.1               h27087fc_0    conda-forge  
gfortran_impl_linux-64    13.1.0               hd511a9b_0    conda-forge  
graphite2                 1.3.13            h58526e2_1001    conda-forge  
gsl                       2.7                  he838d99_0    conda-forge  
gxx_impl_linux-64         13.1.0               hc4be1a9_0    conda-forge  
h5py                      3.7.0           nompi_py39h817c9c5_102    conda-forge  
harfbuzz                  6.0.0                h8e241bc_0    conda-forge  
hdf5                      1.12.2          nompi_h4df4325_100    conda-forge  
icu                       70.1                 h27087fc_0    conda-forge  
jpeg                      9e                   h0b41bf4_3    conda-forge  
kernel-headers_linux-64   2.6.32              he073ed8_15    conda-forge  
keyutils                  1.6.1                h166bdaf_0    conda-forge  
krb5                      1.19.3               h08a2579_0    conda-forge  
ld_impl_linux-64          2.40                 h41732ed_0    conda-forge  
lerc                      4.0.0                h27087fc_0    conda-forge  
libblas                   3.9.0           17_linux64_openblas    conda-forge  
libcblas                  3.9.0           17_linux64_openblas    conda-forge  
libcurl                   7.86.0               h2283fc2_1    conda-forge  
libdeflate                1.14                 h166bdaf_0    conda-forge  
libedit                   3.1.20191231         he28a2e2_2    conda-forge  
libev                     4.33                 h516909a_1    conda-forge  
libexpat                  2.5.0                hcb278e6_1    conda-forge  
libffi                    3.4.2                h7f98852_5    conda-forge  
libgcc-devel_linux-64     13.1.0               he3cc6c4_0    conda-forge  
libgcc-ng                 13.1.0               he5830b7_0    conda-forge  
libgfortran-ng            13.1.0               h69a702a_0    conda-forge  
libgfortran5              13.1.0               h15d22d2_0    conda-forge  
libglib                   2.74.1               h7a41b64_0    conda-forge  
libgomp                   13.1.0               he5830b7_0    conda-forge  
libiconv                  1.17                 h166bdaf_0    conda-forge  
liblapack                 3.9.0           17_linux64_openblas    conda-forge  
libnghttp2                1.52.0               h61bc06f_0    conda-forge  
libnsl                    2.0.1                hd590300_0    conda-forge  
libopenblas               0.3.23          pthreads_h80387f5_0    conda-forge  
libpng                    1.6.39               h753d276_0    conda-forge  
libsanitizer              13.1.0               hfd8a6a1_0    conda-forge  
libsqlite                 3.44.2               h2797004_0    conda-forge  
libssh2                   1.11.0               h0841786_0    conda-forge  
libstdcxx-devel_linux-64  13.1.0               he3cc6c4_0    conda-forge  
libstdcxx-ng              13.1.0               hfd8a6a1_0    conda-forge  
libtiff                   4.4.0                h82bc61c_5    conda-forge  
libuuid                   2.38.1               h0b41bf4_0    conda-forge  
libwebp-base              1.3.0                h0b41bf4_0    conda-forge  
libxcb                    1.13              h7f98852_1004    conda-forge  
libxml2                   2.10.3               hca2bb57_4    conda-forge  
libzlib                   1.2.13               hd590300_5    conda-forge  
make                      4.3                  hd18ef5c_1    conda-forge  
natsort                   8.4.0              pyhd8ed1ab_0    conda-forge  
ncurses                   6.4                  hcb278e6_0    conda-forge  
numpy                     1.26.2           py39h474f0d3_0    conda-forge  
openssl                   3.2.0                hd590300_1    conda-forge  
packaging                 23.2               pyhd8ed1ab_0    conda-forge  
pandas                    2.1.4            py39hddac248_0    conda-forge  
pango                     1.50.14              hd33c08f_0    conda-forge  
pcre2                     10.37                hc3806b6_1    conda-forge  
pip                       23.3.1             pyhd8ed1ab_0    conda-forge  
pixman                    0.40.0               h36c2ea0_0    conda-forge  
pkg-config                0.29.2            h36c2ea0_1008    conda-forge  
pthread-stubs             0.4               h36c2ea0_1001    conda-forge  
python                    3.9.18          h0755675_0_cpython    conda-forge  
python-dateutil           2.8.2              pyhd8ed1ab_0    conda-forge  
python-tzdata             2023.3             pyhd8ed1ab_0    conda-forge  
python_abi                3.9                      4_cp39    conda-forge  
pytz                      2023.3.post1       pyhd8ed1ab_0    conda-forge  
r-base                    4.2.1                h7880091_2    conda-forge  
readline                  8.2                  h8228510_1    conda-forge  
scipy                     1.11.4           py39h474f0d3_0    conda-forge  
sed                       4.8                  he412f7d_0    conda-forge  
setuptools                68.2.2             pyhd8ed1ab_0    conda-forge  
six                       1.16.0             pyh6c4a22f_0    conda-forge  
sysroot_linux-64          2.12                he073ed8_15    conda-forge  
tk                        8.6.12               h27826a3_0    conda-forge  
tktable                   2.10                 hb7b940f_3    conda-forge  
tzdata                    2023c                h71feb2d_0    conda-forge  
wheel                     0.42.0             pyhd8ed1ab_0    conda-forge  
xorg-kbproto              1.0.7             h7f98852_1002    conda-forge  
xorg-libice               1.0.10               h7f98852_0    conda-forge  
xorg-libsm                1.2.3             hd9c2040_1000    conda-forge  
xorg-libx11               1.8.4                h0b41bf4_0    conda-forge  
xorg-libxau               1.0.11               hd590300_0    conda-forge  
xorg-libxdmcp             1.1.3                h7f98852_0    conda-forge  
xorg-libxext              1.3.4                h0b41bf4_2    conda-forge  
xorg-libxrender           0.9.10            h7f98852_1003    conda-forge  
xorg-libxt                1.3.0                hd590300_0    conda-forge  
xorg-renderproto          0.11.1            h7f98852_1002    conda-forge  
xorg-xextproto            7.3.0             h0b41bf4_1003    conda-forge  
xorg-xproto               7.0.31            h7f98852_1007    conda-forge  
xz                        5.2.6                h166bdaf_0    conda-forge  
zlib                      1.2.13               hd590300_5    conda-forge  
zstd                      1.5.2                h3eb15da_6    conda-forge  
