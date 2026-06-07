#!/usr/bin/env bash
#
# Reproducibly fetch the real SARS-CoV-2 data used in the real-genome evaluation
# (paper Section "Real-Genome Evaluation") from NCBI. Produces:
#   data/sarscov2_ref.fasta         -- reference NC_045512.2 (29,903 bp)
#   data/sarscov2_collection.fasta  -- complete genomes, 29,800-29,950 bp
#
# Note: the set of accessions returned by NCBI changes over time, so the exact
# collection is only approximately reproducible; the qualitative results
# (unaligned collapse pathology vs. reference-aligned recovery) are robust.
set -euo pipefail
mkdir -p data

EUTILS="https://eutils.ncbi.nlm.nih.gov/entrez/eutils"

curl -s "${EUTILS}/efetch.fcgi?db=nuccore&id=NC_045512.2&rettype=fasta&retmode=text" \
    -o data/sarscov2_ref.fasta

curl -s "${EUTILS}/esearch.fcgi?db=nuccore&term=txid2697049%5BOrganism%5D+AND+complete+genome%5BTitle%5D+AND+29800:29950%5BSLEN%5D&retmax=80" \
    | grep -oE "<Id>[0-9]+</Id>" | sed 's/<[^>]*>//g' > data/ids.txt

ids=$(paste -sd, data/ids.txt)
curl -s "${EUTILS}/efetch.fcgi?db=nuccore&id=${ids}&rettype=fasta&retmode=text" \
    -o data/sarscov2_collection.fasta

echo "reference: $(grep -c '^>' data/sarscov2_ref.fasta) seq"
echo "collection: $(grep -c '^>' data/sarscov2_collection.fasta) genomes"
