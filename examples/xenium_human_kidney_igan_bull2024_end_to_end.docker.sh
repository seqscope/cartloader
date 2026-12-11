#!/bin/bash
set -euo pipefail

##########################################################################################################
# NOTE: This is an end-to-end example of running cartloader (in docker) on a public Xenium human kidney
# dataset from patients with IgA nephropathy (Bull et al. 2024; GEO GSE264334), reformatted into the
# standard Xenium output layout (transcripts.csv.gz, cells.csv.gz, cell_boundaries.csv.gz,
# analysis/clustering/..., morphology.ome.tif).
#
# The whole pipeline is one `run_together` command in the prebuilt image, the same as in the
# "Quick Start with Docker" guide.
#
# The input is downloaded once (about 1.5 GB) into ${REAL_INDIR}; delete or move it to download again.
# To use a copy you already have, set REAL_INDIR to a directory holding those files before running.
#
# Output layout (everything under ${REAL_OUTDIR}/${ID}/):
#   run_together.mk, run_together.resolved.json   the generated Makefile and the resolved settings
#   mk/                                           per-stage done flags (rerun this script to resume)
#   tsv/                                          converted SGE
#   fic/                                          FICTURE models, factor maps, cell analyses
#   cartl/${ID}/                                  catalog.yaml + PMTiles: the deployable result
# The container runs as root, so on Linux these files are owned by root.
IMAGE="hyunminkang/cartloader:latest"
SCRIPTDIR="$(cd "$(dirname "$0")" && pwd)"
REAL_OUTDIR="${REAL_OUTDIR:-${SCRIPTDIR}/out}"
REAL_INDIR="${REAL_INDIR:-${SCRIPTDIR}/data}"
##########################################################################################################

docker pull ${IMAGE}

URL=https://cartostore.s3.amazonaws.com/data/batch%3D2026_05/xenium-geo-public-dataset-collection/xenium-human-kidney-igan-bull2024-20260516/gse264334-reformatted.tar.gz
ID=xenium-human-kidney-igan-bull2024

## Download and unpack the input (skipped when the transcripts are already in REAL_INDIR)
mkdir -p ${REAL_OUTDIR} ${REAL_INDIR}
if [ ! -e "${REAL_INDIR}/transcripts.csv.gz" ]; then
    wget -O ${REAL_INDIR}/gse264334-reformatted.tar.gz ${URL}
    tar xzf ${REAL_INDIR}/gse264334-reformatted.tar.gz -C ${REAL_INDIR} --strip-components=1
    rm ${REAL_INDIR}/gse264334-reformatted.tar.gz
fi

## input/output directories inside the container; paths given to run_together are container paths
INDIR=/data
OUTDIR=/out

THREADS=4
JOBS=4

## Run the whole pipeline. Without --width/--n-factor the 10x_xenium profile's defaults apply
## (12 um hexagons; 12, 24 and 48 factors). --bin-count 50 groups the genes into 50 bins for the
## point layers instead of the default 500, which makes packaging faster for a quick test.
docker run --rm -v ${REAL_OUTDIR}:${OUTDIR} -v ${REAL_INDIR}:${INDIR} ${IMAGE} \
    run_together \
    --platform 10x_xenium \
    --in-dir ${INDIR} \
    --out-dir ${OUTDIR}/${ID} \
    --id ${ID} \
    --bin-count 50 \
    --threads ${THREADS} -j ${JOBS}

## To publish to S3, rerun the same command with --s3-upload (only the upload stage runs), mounting
## your AWS credentials read-only, e.g.
##   docker run --rm -v ${REAL_OUTDIR}:${OUTDIR} -v ${REAL_INDIR}:${INDIR} -v ${HOME}/.aws:/root/.aws:ro ${IMAGE} \
##     run_together <options above> --s3-upload --collection <collection> [--s3-prefix s3://<bucket>/<prefix>]
## See the Publishing section of the run_together reference.
