#!/bin/bash
# Starts, in the background, the download of the PC2 data (ForStudents_PC2.zip, 2.1 GB,
# from the release "data-2026-27") into ~/BMSi/PC2_RNAseq, unless they are already there
# or already being downloaded. Called when the codespace is created (setup_data.sh) and
# every time its window opens (start_rstudio.sh), so a download that did not start or
# was interrupted is started again. Progress: ~/BMSi/PC2_download.log
RELEASE=https://github.com/AlfonsoOA/bmsi-practicals/releases/download/data-2026-27
DEST=~/BMSi/PC2_RNAseq
[ -d ~/BMSi ] || exit 0
if [ -d "$DEST/ForStudents" ] || [ -s "$DEST/raw/NaCl3.fastq.gz" ]; then exit 0; fi   # already there (4.3 moves them out of ForStudents)
if pgrep -f "PC2_download_job" > /dev/null 2>&1; then exit 0; fi                     # already downloading
mkdir -p "$DEST"
setsid nohup bash -c '
  # PC2_download_job
  cd "'"$DEST"'" || exit 1
  echo "Downloading ForStudents_PC2.zip (2.1 GB, a few minutes)..."
  for try in 1 2 3; do
    if curl -fsSL --retry 3 -o ForStudents_PC2.zip "'"$RELEASE"'/ForStudents_PC2.zip" && unzip -n -q ForStudents_PC2.zip; then
      rm -f ForStudents_PC2.zip; echo "PC2 data ready"; exit 0
    fi
    echo "Attempt $try failed, retrying..."; rm -f ForStudents_PC2.zip; sleep 10
  done
  echo "WARNING: the PC2 data could not be downloaded. Run: bash /workspaces/bmsi-practicals/.devcontainer/get_pc2_data.sh"
' > ~/BMSi/PC2_download.log 2>&1 < /dev/null &
echo "PC2 data are being downloaded in the background (see ~/BMSi/PC2_download.log)."
