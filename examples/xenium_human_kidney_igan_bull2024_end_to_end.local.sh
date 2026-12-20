#!/bin/bash
set -euo pipefail

##########################################################################################################
# NOTE: This is an end-to-end example of running cartloader (installed locally) on a public Xenium human
# kidney dataset from patients with IgA nephropathy (Bull et al. 2024; GEO GSE264334), reformatted into
# the standard Xenium output layout (transcripts.csv.gz, cells.csv.gz, cell_boundaries.csv.gz,
# analysis/clustering/..., morphology.ome.tif).
#
# The whole pipeline is one `cartloader run_together` command, the same as in the
# "Quick Start Locally" guide. `cartloader` must be on your PATH (see the installation guide); its
# bundled tools are found under its submodules/ directory.
#
# The input is downloaded once (about 1.5 GB) into ${INDIR}; delete or move it to download again.
# To use a copy you already have, set INDIR to a directory holding those files before running.
#
# Output layout (everything under ${OUTDIR}/${ID}/):
#   run_together.mk, run_together.resolved.json   the generated Makefile and the resolved settings
#   mk/                                           per-stage done flags (rerun this script to resume)
#   tsv/                                          converted SGE
#   fic/                                          FICTURE models, factor maps, cell analyses
#   cartl/${ID}/                                  catalog.yaml + PMTiles: the deployable result
OUTDIR="${OUTDIR:-./out}"
INDIR="${INDIR:-${OUTDIR}/outs}"
##########################################################################################################

URL=https://cartostore.s3.amazonaws.com/data/batch%3D2026_05/xenium-geo-public-dataset-collection/xenium-human-kidney-igan-bull2024-20260516/gse264334-reformatted.tar.gz
ID=xenium-human-kidney-igan-bull2024

## Download and unpack the input (skipped when the transcripts are already in INDIR)
mkdir -p ${OUTDIR} ${INDIR}
if [ ! -e "${INDIR}/transcripts.csv.gz" ]; then
    wget -O ${INDIR}/gse264334-reformatted.tar.gz ${URL}
    tar xzf ${INDIR}/gse264334-reformatted.tar.gz -C ${INDIR} --strip-components=1
    rm ${INDIR}/gse264334-reformatted.tar.gz
fi

THREADS=4
JOBS=4

## Run the whole pipeline. Without --width/--n-factor the 10x_xenium profile's defaults apply
## (12 um hexagons; 12, 24 and 48 factors). --bin-count 50 groups the genes into 50 bins for the
## point layers instead of the default 500, which makes packaging faster for a quick test.
cartloader run_together \
    --platform 10x_xenium \
    --in-dir ${INDIR} \
    --out-dir ${OUTDIR}/${ID} \
    --id ${ID} \
    --bin-count 50 \
    --threads ${THREADS} -j ${JOBS}

## To publish to S3, rerun the same command with --s3-upload (only the upload stage runs), e.g.
##   cartloader run_together <options above> --s3-upload --collection <collection> [--s3-prefix s3://<bucket>/<prefix>]
## See the Publishing section of the run_together reference.
