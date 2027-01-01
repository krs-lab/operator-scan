# operator-scan
Script to find similar operator sequences in genome space

- **Author:** Visnu
- **Lab / PI:** Schmitz Lab/ Karl Schmitz
- **Status:** in-progress
- **Last updated:** 2026-12-29

---

## 0. To do :white_check_mark:

- [x] Get Mtb H37Rv & Msm mc^2 155 genomes + gene annotations from NCBI
- [x] Get sequence motif 
- [ ] Search both strands of each genome, allowing 0, 1, 2 mm (mismatch)
- [ ] Map hits in -300 to +10 window
- [ ] Control: Scramble motif, scan, and map to compare 

---

## 1. Log :white_check_mark:

**install** conda and ncbi-tools and **get** the genomes 

```bash

# ----------------------------------------
#  installation 
# ----------------------------------------

# install conda env 
cd ~
wget https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-Linux-x86_64.sh
bash Miniforge3-Linux-x86_64.sh -b -p /home/visnu/condaHome
/home/visnu/condaHome/bin/conda init bash
rm ~/Miniforge3-Linux-x86_64.sh

# install ncbi cli tools 
conda create -n ncbi -c conda-forge ncbi-datasets-cli
conda activate ncbi
datasets --version
# datasets version: 18.44.0

# ----------------------------------------
#  get and check genome 
# ----------------------------------------

# get genome 
mkdir -p genomes
cd genomes
conda activate ncbi # if not activated already
bash 1_download_genomes.sh

# check genome 
for ACC in GCF_000195955.2 GCF_000015005.1; do
  D=$ACC/ncbi_dataset/data/$ACC
  echo "=== $ACC ==="
  head -n 1 $D/${ACC}_*_genomic.fna
  grep -c ">" $D/*_genomic.fna
  awk '$3=="gene"' $D/genomic.gff | wc -l
done

```

**motif** seq grabbed from Anderson et al. 2026 bioRxiv 

```bash
# operator seq motif 
CGTCAACNNNNNGTTGACG
```

**scan** genome for motif hits 

```bash
# activate python env containing req packages 
source /home/visnu/venvPyAnalysis/bin/activate

# scan for op motif 
python3 3_scan_motif.py genomes_dir/ > clpc2_op_hits.tsv
```

**map** motif hits on genome

```bash 
# mapping 
python3 4_map_hits_v3.py clpc2_op_hits.tsv annotation_spp.gff > ./output/location/mapped_hits_spp.tsv

# plotting hits 
python3 4.1_plot_hits_mapped_v2.py -mm 2 dir/w/mapped_hits_spp.tsv annotation_spp.gff
```

**control** with scrambled motif seq 

```bash 
# scramble motif seq 
python3 5_motif_scrambler_v0.py CGTCAACNNNNNGTTGACG

# scan for hits 
python3 3.0_scan_motif_v2.py genomes/ -scr dir/w/scr_motifs.tsv -mode numpy > scr_op_hits.tsv

# map hits 
python3 4.0_map_hits_v4.py -real MOTIFsTRING real_hits.tsv gene_anno_spp.gff > destination/mapped_hits_spp.tsv
	# real 
python3 4.0_map_hits_v4.py -scr dir/scr_motifs.tsv scr_hits.tsv gene_anno_spp.gff > dest/mapped_scr_hits_spp.tsv
	# scr

# plot mapped hits: real + scr 
python3 4.1_plot_hits_mapped_v5.py -real-map dir/mmapped_hits_spp.tsv -scr-map dir/mapped_scr_hits_spp.tsv -mm 2 gene_anno_spp.gff
```


## 2. Run on :white_check_mark:

| Machine | Path | Notes |
|---|---|---|
| Local machine | Linux mint 22 LTS |  |


## 3. References 

