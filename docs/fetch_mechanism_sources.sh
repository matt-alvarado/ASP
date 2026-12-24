#!/bin/bash
# Fetch the external mechanism sources the deck builders read, at the versions the committed decks were built from,
# and print the environment variables to export.  Usage: docs/fetch_mechanism_sources.sh [target_dir]
# Needs github.com and mcm.york.ac.uk.  The Alvarado & Prinn (2009) JGR tables (Otavi, Alaska, Timbavati cases) must be
# downloaded by hand from the paper's Supporting Information (the publisher's site blocks scripted downloads).
set -e
R=${1:-$HOME/asp_sources}; mkdir -p "$R"; cd "$R"
clone() {  # url dir ref sparse-paths...
  local u=$1 d=$2 ref=$3; shift 3
  [ -d "$d" ] || git clone -q --filter=blob:none --no-checkout "$u" "$d"
  (cd "$d" && git sparse-checkout set --no-cone "$@" && { git cat-file -e "$ref^{commit}" 2>/dev/null || git fetch -q origin "refs/tags/$ref:refs/tags/$ref"; } && git checkout -q "$ref")
}
clone https://github.com/USEPA/CMAQ        cmaq      13c473c8e834ca6ee5fcff468e16b015362e83be CCTM/src/MECHS CCTM/src/aero      # main, 9 Oct 2026
clone https://github.com/geoschem/geos-chem geos-chem 14.8.0    KPP/fullchem
clone https://github.com/wrf-model/WRF      wrf       081a9b97fa3ceb5211af1c3f670dc5c22d47545b chem/KPP/mechanisms/t1_mozcart   # master, 22 Oct 2026
clone https://github.com/AtChem/AtChem2     AtChem2   f876721f4705b9d1f5d1cf9fbd93d8c3108358b3 mcm                              # master, 13 Oct 2026
if [ ! -d mcm331/mcm_3-3-1_windows ]; then
  mkdir -p mcm331 && curl -sfL https://mcm.york.ac.uk/static/MCM/download/mcm_3-3-1.zip -o mcm331/mcm_3-3-1.zip
  unzip -q mcm331/mcm_3-3-1.zip -d mcm331
fi
cat <<EOF
export ASP_CMAQ_DIR=$R/cmaq
export ASP_GEOSCHEM_DIR=$R/geos-chem
export ASP_WRF_DIR=$R/wrf
export ASP_ATCHEM2_DIR=$R/AtChem2
export ASP_MCM_DIR=$R/mcm331/mcm_3-3-1_windows
export ASP_JGR_TABLES_DIR=$R/jgr    # put jgrd15228-sup-000{2,3,4}-ts0{1,2,3}.txt here
EOF
