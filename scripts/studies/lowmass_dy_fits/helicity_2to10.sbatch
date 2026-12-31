#!/bin/bash
#SBATCH --partition=submit
#SBATCH --array=0-15
#SBATCH --cpus-per-task=16
#SBATCH --mem=20G
#SBATCH --time=02:00:00

# Submit from the WRemnants PR checkout. First populate <shards>/inputs with
# sorted, absolute paths to all merged nominal 2-10 GeV ROOT files.
# sbatch -o <shards>/%j.log helicity_2to10.sbatch <shards>
# After all jobs, use merge_helicity_2to10.py <shards> 16 <output> --events 623208017.
set -e
export out=${1:?pass the absolute path to the shards directory}
singularity exec --bind /tmp,/home/submit,/work/submit,/scratch/submit,/ceph/submit,/cvmfs /cvmfs/unpacked.cern.ch/gitlab-registry.cern.ch/bendavid/cmswmassdocker/wmassdevrolling:latest env PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 bash -c 'source setup.sh && set -e
idx=$SLURM_ARRAY_TASK_ID
export out="$out/$idx"
mkdir -p "$out"
tmp=$(mktemp -d)
base=/scratch/submit/cms/wmass/NanoAOD
mapfile -t files < "$out/../inputs"
for ((i=idx;i<${#files[@]};i+=16)); do
  path=${files[i]}
  dest=$tmp/${path#$base/}
  mkdir -p "${dest%/*}"
  ln -s "$path" "$dest"
  echo "$path"
done > "$out/files"
python3 -u scripts/histmakers/w_z_gen_dists.py --era 2016PostVFP --filterProcs Zmumu2to10_2016PostVFP --massZgenBins 2 10 --maxFiles -1 -j 16 -o "$out" --forceDefaultName --noScaleToData --dataPath "$tmp"'
