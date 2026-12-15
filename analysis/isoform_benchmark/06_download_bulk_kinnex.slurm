#!/bin/bash -l
#SBATCH --job-name=dl_bulk_kinnex
#SBATCH --clusters=mindwell
#SBATCH --partition=interactive
#SBATCH --account=lp_lig
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=06:00:00

# Download the SMaHT bulk Kinnex (PacBio Revio, UWSC) data of COLO829T / COLO829BL
# (open access, data.smaht.org; isoseq 4.2.0 + pigeon 1.3.0 vs GENCODE v47, GRCh38)
# and verify md5s. URLs and md5s were taken from the portal search
#   https://data.smaht.org/search/?type=File&assays.display_title=Kinnex&format=json
# (fields open_data_url, md5sum). The FLNC BAMs are kept for later read-level checks.

set -euo pipefail
source "${SLURM_SUBMIT_DIR:-$PWD}/analysis/isoform_benchmark/config.sh"

DATA=${DATA_COLO}
RAW=${DATA}/bulk_kinnex_smaht/raw
S3=https://smaht-open-data-public.s3.amazonaws.com/smaht-production/wfoutput

mkdir -p "${RAW}/portal_json"
cd "${RAW}"

# local_name accession uuid/file md5
read -r -d '' FILES <<'EOF' || true
COLO829T.pigeon_isoform.gff SMAFIYBH8OE5 450ce1f9-e0c4-43ea-b1ae-24915384cce5/SMAFIYBH8OE5.gff 7934e44c855d248eab651b9316b6ce06
COLO829T.pigeon_classification.txt SMAFIZ1PEWKK be9d4e8d-db46-4b0e-b6cd-223b66dd7f40/SMAFIZ1PEWKK.txt d25f9caba2c58ec134f1507a64591be5
COLO829T.pigeon_junction.txt SMAFIJIFCE7K 568271d3-6707-4e04-a0b8-f8e88654f085/SMAFIJIFCE7K.txt 823b8d0f175695aca98fa3620f093df9
COLO829T.flnc.aligned.sorted.bam SMAFI23EHXSO 3963ee5d-8307-4a4a-ade9-6e0ac4594b9f/SMAFI23EHXSO.bam bb188fb45d1b307f1378913a77b6928b
COLO829BL.pigeon_isoform.gff SMAFINXC9R87 c1292e91-b1f9-4b96-bf1b-bd5e44771315/SMAFINXC9R87.gff 3db8fc0fc24cee9260635eb98e7509d1
COLO829BL.pigeon_classification.txt SMAFIB22SE7M 8a2ee63b-db50-405d-9bf2-9dcbb1b5385e/SMAFIB22SE7M.txt 250c75cd6205644d846f78a0fd7c5854
COLO829BL.pigeon_junction.txt SMAFI9AGST3Q 890316b6-8b6f-4f7d-8f03-c3232d4649d9/SMAFI9AGST3Q.txt d6a7f6968e875defa4ae00a61fdc1903
COLO829BL.flnc.aligned.sorted.bam SMAFIVHPE43Y 8c351d68-13b8-49b0-a004-b2ecef78629d/SMAFIVHPE43Y.bam 2bb7e5e15958f46647c922257b8d2836
EOF

: > md5sums.txt
while read -r name acc key md5; do
	[[ -z "${name}" ]] && continue
	echo "${md5}  ${name}" >> md5sums.txt
	# portal metadata for provenance
	curl -sSfL --retry 5 -H 'Accept: application/json' \
		-o "portal_json/${acc}.json" "https://data.smaht.org/${acc}/?format=json" || \
		echo "WARNING: could not fetch portal JSON for ${acc}" >&2
	if [[ -s "${name}" ]] && echo "${md5}  ${name}" | md5sum -c --status; then
		echo "[$(date)] ${name} already present and verified"
		continue
	fi
	echo "[$(date)] Downloading ${name} (${acc})"
	curl -sSfL --retry 5 --retry-delay 30 -C - -o "${name}" "${S3}/${key}"
done <<< "${FILES}"

echo "[$(date)] Verifying checksums"
md5sum -c md5sums.txt

for s in COLO829T COLO829BL; do
	bam=${s}.flnc.aligned.sorted.bam
	if [[ ! -s ${bam}.bai ]]; then
		echo "[$(date)] Indexing ${bam}"
		"${ENV_RUN[@]}" samtools index -@ "${SLURM_CPUS_PER_TASK:-4}" "${bam}"
	fi
done

chmod a-w COLO829*.gff COLO829*.txt COLO829*.bam COLO829*.bai || true
ls -la
echo "[$(date)] Done"
