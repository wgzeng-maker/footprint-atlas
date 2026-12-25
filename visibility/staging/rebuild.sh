#!/usr/bin/env bash
# Optional, local files only. Run from any directory with a fresh output directory.
set -euo pipefail
if [[ $# != 3 || ( $1 != raw && $1 != mapped ) ]]; then
  printf 'Usage: bash rebuild.sh {raw|mapped} INPUT_DIRECTORY NEW_OUTPUT_DIRECTORY\n' >&2
  exit 2
fi
mode=$1
src=$(cd "$2" && pwd)
here=$(cd "$(dirname "$0")" && pwd)
mkdir -- "$3"
cd "$3"
export LC_ALL=C PYTHONDONTWRITEBYTECODE=1
for f in mm10.2bit island.gz strains.tbi; do
  ln -s "$src/$f" "$f"
done
if [[ -d "$src/vcf" ]]; then
  ln -s "$src/vcf" vcf
else
  ln -s "$src/strains.vcf.gz" strains.vcf.gz
fi
grep -E ' (mm10.2bit|island.gz|strains.tbi)$' "$here/staging.sha256" | sha256sum -c -
python3 "$here/reference.py"
gzip -dc island.gz | awk '$2=="chr1"||$2=="chr3"||$2=="chr6"{print $2,$3-500,$4+500}' > targets
if [[ $mode == raw ]]; then
  for mate in 100 150; do
    g++ -std=c++17 -O3 -DMATE="$mate" "$here/map.cpp" -o "map$mate"
  done
  for spec in '84 150 9500000' '85 150 15000000' '82 100 5500000' '87 100 4000000'; do
    read -r run mate count <<< "$spec"
    test -f "$src/ERR136611$run.sra"
    vdb-dump "$src/ERR136611$run.sra" -C READ -R "1-$count" -f tab |
      "./map$mate" | gzip -1n > "mapped$run.gz"
  done
else
  for run in 84 85 82 87; do
    ln -s "$src/mapped$run.gz" "mapped$run.gz"
  done
fi
grep ' mapped' "$here/staging.sha256" | sha256sum -c -
python3 "$here/scan.py" 84
python3 "$here/scan.py" 85
python3 "$here/variants.py"
python3 "$here/prep.py"
sha256sum -c "$here/staging.sha256"
g++ -std=c++17 -O3 "$here/unique.cpp" -o unique
python3 "$here/words.py" | ./unique > uniq
python3 "$here/../run.py" --staging "$PWD"
