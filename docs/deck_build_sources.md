# External sources for the deck builders

The mechanism deck builders read mechanism files from other projects. Their locations are set with environment
variables. The defaults are the paths on the machine where the decks were first built (`/home/claude/...`).
`docs/fetch_mechanism_sources.sh [dir]` fetches everything that can be fetched by script and prints the `export` lines.

| Variable | Contents | Pinned version | Used by |
|---|---|---|---|
| `ASP_CMAQ_DIR` | USEPA CMAQ checkout (`CCTM/src/MECHS`, `CCTM/src/aero`) | main `13c473c8e` (9 Oct 2026) | CB6r5, SAPRC07TC/TIC, CRACMM2/3 (`mech2asp`, `cmaq_ae`, `cmaq_oa`, `cmaq_het`, `photofit`, `build_cb6r5_decks`) |
| `ASP_GEOSCHEM_DIR` | GEOS-Chem checkout (`KPP/fullchem/fullchem.eqn`) | tag 14.8.0 | GCHEM (`gc_kpp`) |
| `ASP_WRF_DIR` | WRF checkout (`chem/KPP/mechanisms/t1_mozcart`) | master `081a9b97` (22 Oct 2026); mechanism tag MZ148_T1mozcart_20170323 | MOZT1 (`t1_kpp`) |
| `ASP_MCM_DIR` | `mcm_3-3-1_windows/` from https://mcm.york.ac.uk/static/MCM/download/mcm_3-3-1.zip | MCM 3.3.1 | MCM331 (`mcm_kpp`) |
| `ASP_ATCHEM2_DIR` | AtChem2 checkout (`mcm/peroxy-radicals_v3.3.1`) | master `f876721` (13 Oct 2026) | MCM331 (`mcm2asp`) |
| `ASP_JGR_TABLES_DIR` | Alvarado & Prinn (2009, JGR) auxiliary material: tables S1-S3 (`jgrd15228-sup-0002-ts01.txt`, `-0003-ts02.txt`, `-0004-ts03.txt`), S4, Table 1 and readme | Alvarado & Prinn (2009), JGR 114, D09306, doi:10.1029/2008JD011144 | Otavi, Alaska, Timbavati cases of every mechanism builder (Williams does not need them). Committed in `CB6r5Translation/jgr_tables/`, the default; the variable overrides it. |
| `ASP_PAPERS_DIR` | Paper PDFs for `CB6r5Translation/observations/extract_observations.py`: Alvarado & Prinn (2009) JGR (paywalled; name containing `2008JD011144`) and Alvarado et al. (2015) ACP 15, 6667 (open access, https://acp.copernicus.org/articles/15/6667/2015/acp-15-6667-2015.pdf) | publisher versions (page numbers and panel boxes are for their layouts) | Re-digitizing the observations only; the output `observed_raw.json` is committed. Not committed (copyright). With the publisher PDFs of both papers (Wiley's download name is accepted), the extractor reproduces the committed `observed_raw.json` byte for byte (checked 24 Dec 2026). |
| `NEIVA_DIR` | NEIVA v1.0 (`neivav1.0`) | - | NEIVA builder |

The pins are the last commits before the mechanism decks were built (29-30 Oct 2026). GEOS-Chem uses the release named
in `MozGCTranslation/README.md`.

## Build order (per case)

1. `CB6r5Translation/build_cb6r5_decks.py <case>`, then `CB6r5Translation/cmaq_het.py ../InorganicInputDecks/<case>_CB6r5 CB6r5`
2. `CB6r5Translation/build_mech_decks.py <case>` (SAPRC07TC/TIC, CRACMM2/3), then `cmaq_het.py` on each of those decks
3. `MozGCTranslation/build_gc_decks.py <case>` and `build_t1_decks.py <case>`. Both apply `moz_oa` themselves; do not run it again.
4. `cd MCMTranslation && PYTHONPATH=. python3 build_mcm_decks.py <case>`
5. `InorganicInputDecks/make_nitrate_groups.py <deck dirs>`
6. Decks built from the Williams mechanism decks: `WilliamsFlatsTranslation/build_williamsflats_decks.py`,
   `PublishedPlumesTranslation/build_plume_decks.py`

`build_mech_decks.py` sets the run length (`RUN_MIN`) only on the case decks it was asked to build.
(It used to reset every deck in `InorganicInputDecks`, including the Decker decks.)

## Check of the committed decks (24 Dec 2026)

Williams was rebuilt from the pinned sources through steps 1-6:

* CB6r5, SAPRC07TC, SAPRC07TIC, CRACMM2, MCM331: byte-identical to the committed decks.
* CRACMM3, GCHEM, MOZT1: identical except comment lines. The committed CRACMM3 files had a repeated comment line, and
  the GCHEM/MOZT1 headers still described the old IVOC chains. The rebuilt headers are committed, and the
  WilliamsFlats and Decker decks copied from them changed in comments only.
* Otavi, Alaska, Timbavati (JGR tables S1-S3 from the paper's auxiliary material): all eight mechanisms rebuilt through
  steps 1-5. Same result as Williams: CB6r5, SAPRC07TC/TIC, CRACMM2 and MCM331 byte-identical; CRACMM3, GCHEM and
  MOZT1 identical except the same comment lines, whose rebuilt versions are committed.
