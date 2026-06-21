#!/usr/bin/env bash
# Install DeepBGC per official docs: https://github.com/Merck/deepbgc
set -euo pipefail

CONDA="${CONDA:-$HOME/miniconda3/bin/conda}"
ENV_NAME="${DEEPBGC_ENV:-deepbgc}"

"$CONDA" config --add channels bioconda
"$CONDA" config --add channels conda-forge
"$CONDA" tos accept --override-channels --channel https://repo.anaconda.com/pkgs/main || true
"$CONDA" tos accept --override-channels --channel https://repo.anaconda.com/pkgs/r || true

"$CONDA" create -n "$ENV_NAME" -y python=3.7 hmmer prodigal
"$CONDA" install -n "$ENV_NAME" -y pip setuptools wheel

ENV_BIN="$("$CONDA" info --base)/envs/$ENV_NAME/bin"
"$ENV_BIN/pip" install 'biopython==1.76' deepbgc

# Patch alphabet for GenBank output (DeepBGC + Biopython compatibility)
UTIL="$("$CONDA" info --base)/envs/$ENV_NAME/lib/python3.7/site-packages/deepbgc/util.py"
python3 - "$UTIL" <<'PY'
import pathlib, sys
path = pathlib.Path(sys.argv[1])
text = path.read_text()
needle = "    record.annotations['molecule_type'] = 'DNA'\n"
patch = needle + (
    "    from Bio.Seq import Seq\n"
    "    from Bio.Alphabet import generic_dna\n"
    "    record.seq = Seq(str(record.seq), generic_dna)\n"
)
if "generic_dna" not in text:
    if needle not in text:
        raise SystemExit("Could not find fix_dna_alphabet in deepbgc util.py")
    path.write_text(text.replace(needle, patch, 1))
PY

"$ENV_BIN/deepbgc" download
echo "DeepBGC ready: $ENV_BIN/deepbgc"
