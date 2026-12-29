#!/usr/bin/env bash
set -euo pipefail

# accessions
MTB=GCF_000195955.2      # M. tuberculosis H37Rv
MSM=GCF_000015005.1      # M. smegmatis mc2 155

# log tool version and date
datasets --version > download_log.txt
date -u +"Downloaded: %Y-%m-%d %H:%M UTC" >> download_log.txt

for ACC in $MTB $MSM; do
  datasets download genome accession $ACC \
    --include genome,gff3,gtf,protein,cds \
    --filename ${ACC}.zip
  unzip -o ${ACC}.zip -d ${ACC}
done

# checksums to verify files later
find GCF_* -type f \( -name "*.fna" -o -name "*.gff" -o -name "*.gtf" -o -name "*.faa" \) \
  -exec md5sum {} + >> download_log.txt
