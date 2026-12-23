# Published plume box-model cases

ASP Lagrangian-parcel decks for wildfire plumes that already have published box-model results, so that the baseline
mechanism and the added mechanisms (CB6r5, CRACMM2, CRACMM3, GCHEM, MCM331, MOZT1, SAPRC07TC, SAPRC07TIC) can be
compared with those results and with the observations.

Currently included: **Decker et al. (2021)**, ACP 21, 16293, doi:10.5194/acp-21-16293-2021: F0AM / MCM v3.3.1 (plus
expanded phenolic chemistry) runs for four FIREX-AQ 2019 plumes and one photolysis-off twin.

| Case   | Fire / aircraft                  | Start (UTC, emission time) | Run    | k_dil (s-1) | J x   |
|--------|----------------------------------|----------------------------|--------|-------------|-------|
| WF1    | Williams Flats, WA / NASA DC-8   | 2019-08-07 23:01:04        | 240 min | 11.7e-5    | 0.04  |
| WF2    | Williams Flats, WA / NASA DC-8   | 2019-08-08 00:36:01        | to sunrise (740 min) | 1.6e-5 | 0.04 |
| Dark   | as WF2, photolysis off           | as WF2                     | as WF2 | 1.6e-5      | 0     |
| Castle | Castle, AZ / NOAA Twin Otter     | 2019-08-22 01:01:41        | 156 min | 46e-5      | 0.71  |
| Cow    | 204 Cow, OR / NOAA Twin Otter    | 2019-08-29 01:30:59        | to sunrise (720 min) | 7.6e-5 | 0.66 |

Decks: `InorganicInputDecks/Decker_<CASE>/` (baseline) and `InorganicInputDecks/Decker_<CASE>_<MECH>/`, with Decker's
published initial conditions; and the **observation-matched variants** `Decker_<CASE>obs/` and `Decker_<CASE>obs_<MECH>/`.

### Observation-matched variants

Same as the Decker decks (same k_dil, backgrounds, photolysis, met), except that the initial excess over background of
every species (CO, NO, NO2, HONO, the O3 deficit, all BBVOCs and inorganic emissions, smoke particle number) is
multiplied by one factor f per case. f makes bg + f dCO0 exp(-k_dil age) the least-squares fit (in log space) to the
archived plume-centre CO of all the case's transects at Decker's ages:

| Case | Decker dCO0 (ppb) | fitted dCO0 (ppb) | f |
|------|------|------|------|
| WF1  | 8170 | 7956 | 0.974 |
| WF2, Dark | 8249 | 6225 | 0.755 |
| Castle | 1830 | 1354 | 0.740 |
| Cow  | 2548 | 2107 | 0.827 |

With Decker's k_dil the WF1 error is in the shape of the CO decay, not its level, so f is close to 1 there.

## Files

| File | Purpose |
|------|---------|
| `ponderosa_er.py` -> `ponderosa_er.csv` | Ponderosa pine emission ratios (ppbv per ppmv CO) from NEIVA v1.0: mean of FLAME-4 (Hatch 2015/2017, Stockwell 2015) and FIREX-lab (Koss 2018, Selimovic 2018), as Decker et al. (2019, 2021); isomer sums / PTR fragments that double count are dropped; catechol (1.2) and methylcatechol (0.4) added from Decker 2021; species routed to the baseline mechanism (explicit, carbon-conserving lumps, IVOC bins by C*) with `NEIVATranslation/neiva_map.py`; MVK, MACR, 2-butenal and HCN kept explicit. Needs `NEIVA_DIR`. |
| `extract_obs.py` -> `plume_obs.csv` | FIREX-AQ plume-centre ("top 5 % CO", Peng et al. 2020) means per transect: met, CO, O3, NOx, HONO, NOy, PAN, phenolics, jNO2, aerosol N/S/V. Reads the DC-8 merge (R4) and Twin Otter (N48) ICARTT files from the NASA ASDC archive (Earthdata login). |
| `build_plume_decks.py` | Writes all decks; `case_summary.csv` records the values used. Needs `TUV_DIR` (TUV 5.4). |
| `compare_decker_model.py` | Compares with Decker's own model results that can be computed from concentrations (phenolics remaining, NOx remaining at sunrise, WF2 NOz split at sunset / sunrise); writes `model_vs_decker_model.csv`. |
| `compare_phenolics.py` | Castle and Cow phenolics (phenol, catechol, cresol from the Twin Otter UW I- CIMS) vs. the runs, as dX/dCO; writes `phenolics_vs_obs.csv`. |
| `compare_decker.py` | Interpolates each run to the transect ages (transect time - Decker SI Table S2 emission time) and writes `model_vs_obs.csv` and `stats_vs_decker.csv` (Table S7-style mean/median absolute errors next to Decker's, plus dX/dCO biases). |

## Choices made in the decks

* **Initial and background CO, NO, NO2, HONO, O3, k_dil, start times, run lengths, photolysis attenuation**: Decker SI
  Tables S2, S3, S5 and Sects. 2.3, 2.3.2, exactly as published.
* **BBVOCs**: ER x initial excess CO (Decker Eq. 1), zero background. NH3, SO2, HCl, CH4, CO2 likewise, on top of the
  template background.
* **Castle phenolics from observations** (as Decker, Sect. 2.4.3): phenol, catechol and cresol start at the first
  transect's plume-centre dX/dCO from the archived UW I- CIMS data (phenol 0.66, catechol 1.33, cresol 0.11 ppb/ppm;
  the ERs give 2.13, 1.2 and 0.16). Methylcatechol is not in the archived file and keeps Decker's ER (0.4). The other
  cases use ERs (Decker: their first transects were too old).
* **Dilution**: constant first-order k_dil, applied to every species with the observed background, via a **negative
  mixing parameter** in `ASPInputDeck.in` (T_mix = |value| = 1/k_dil). This needs the common_ASP `asp_v2.2.2` change to
  `DevelopmentDriver.f90`; positive values keep the original T_mix = 2t + b behaviour (checked: the WilliamsFlats deck
  gives identical output before and after).
* **Deposition**: off (inversion height 1000 km); the plumes are aloft.
* **T, P, RH**: median plume-centre values of the case's transects (`plume_obs.csv`).
* **Photolysis**: TUV 5.4 clear-sky table at the fire (lat, lon, ground elevation) and the observed plume altitude,
  UT date of the start, every column x Decker's plume-centre jNO2 attenuation factor (0 for Dark). Decker used measured
  plume-centre J-values (20 of them on the DC-8); the single scale factor is an approximation.
* **Aerosol**: one smoke mode with the FIREX-AQ Williams Flats composition (from the `WilliamsFlats` deck); Nt, Dg, sigma
  from a lognormal fit to the first transect's STP N/S/V, converted to ambient and scaled to emission by the CO dilution
  ratio. Volume is consistent with CO; number is a lower bound (coagulation before the first transect is not undone).
  Decker used the measured surface area with fixed uptake coefficients; ASP computes uptake on its own size distribution.
* **Mechanism decks**: mapped from the baseline deck with the same rules as `WilliamsFlatsTranslation/` (lumping,
  organic-aerosol mapping, photolysis columns rebuilt from the case's table). The Williams-derived mapping tables only
  list the species of the Williams Flats deck, so five baseline species emitted here had no mapping and were silently
  dropped in the lumped mechanisms (CSL - all cresols, catechols, guaiacols -, MVK, MCR, 2-butenal, HC8). They are now
  mapped in `build_plume_decks.EXTRA_MAP` with each family's existing conventions, and the builder stops if any
  emitted baseline species has no mapping:

  | baseline | CB6r5 | CRACMM2/3 | GCHEM | MOZT1 | SAPRC07TC/TIC |
  |---|---|---|---|---|---|
  | CSL | CRES | CSL | CSL | CRESOL | CRES |
  | MVK | ISPD | MVK | MVK | MVK | MVK |
  | MCR | ISPD | MACR | MACR | MACR | MACR |
  | 2-Butenal | ALDX + 2 PAR | ALD | RCHO | CH3CHO | RCHO |
  | HC8 | 8 PAR | HC10 | ALK4 | BIGALK | ALK5 |

  MCM331: catechol, methylcatechol and o-cresol go to the explicit MCM CATECHOL, MCATECHOL and CRESOL (the rest of
  CSL, mostly guaiacols, stays in the baseline CSL lump, which the MCM deck keeps with baseline chemistry).
  CB6r5 and SAPRC07 drop the gas-phase IVOC8/IVOC9 bins (AERO7 has no C* >= 1e4 species), as in the WilliamsFlats decks.

## Known issues

* **Initial CO vs. archived observations.** Decker's initial plume-centre CO (WF1 8.26, WF2 8.33, Castle 1.95,
  Cow 2.62 ppmv) with their k_dil puts the model 20-60 % above the archived top-5 % CO at the transect ages (WF2: the
  model starts at 8.3 ppm; no 1 Hz CO value in any WF2 transect exceeds 6.3 ppm in the R4 merge, DACOM and LGR agree
  within 1 %). Decker's Table S7 reports CO errors of only 3-13 %, so their observations or ages are not reproduced by
  `extract_obs.py`. The absolute errors in `stats_vs_decker.csv` are therefore not directly comparable with Table S7;
  the dX/dCO comparisons are less sensitive to this.
* **Results summary (all 90 runs, `stats_vs_decker.csv`)**: the observation-matched variants cut the CO error to
  8-13 % (Decker: 3-13 %) and the NO2, HONO errors at Castle, WF2 and Cow roughly in half; NO2/CO, HONO/CO and O3/CO
  biases barely change, as expected. In every case and mechanism the plume-centre O3 deficit (observed dO3/dCO about
  -0.009 to -0.014) is under-predicted; CRACMM2/3, GCHEM and MOZT1 come closest, CB6r5, SAPRC07TC/TIC, MCM331 and the
  baseline are furthest (dO3/dCO bias up to +0.011 at Cow). Percent HONO errors at WF1 are dominated by the last
  transects, where observed HONO is near zero.
* Decker constrained the model to a subset of transects (bold in SI Table S2; bolding lost in the text extraction). All
  transects are compared here.
* MOZART-T1 (2017 WRF-Chem T1) has no HONO chemistry: HONO is a passive species in the MOZT1 decks, so the large
  initial HONO gives no OH. This is a property of the mechanism, not of the deck.
* SAPRC07TC/TIC: the smoke mode's lowest-volatility POA bin (VLVPO1) is carried with the AERO7 rows copied from
  CB6r5 (partitioning only). CRACMM2/3: the C* >= 1e4 particle bin (VROCP4OXY2) has no particle phase and is dropped.

## Reproduce

```bash
export NEIVA_DIR=/path/to/NEIVA TUV_DIR=/path/to/TUV/V5.4
python3 ponderosa_er.py
python3 extract_obs.py /path/to/firexaq_ict      # DC-8 merge R4 + Twin Otter files (see CASES in the script)
python3 build_plume_decks.py
# run each deck (InorganicInputDecks/<deck> copied to ./InorganicInputDecks, output in ./OutputFiles), then
python3 compare_decker.py /path/to/runs          # runs/<deck>/OutputFiles/GasOut*.txt
python3 compare_decker_model.py /path/to/runs
python3 compare_phenolics.py /path/to/runs
```

## Comparison with Decker's model results (`compare_decker_model.py`)

Decker's budget results (oxidation fractions by OH / O3 / NO3, nitrocatechol yields) need reaction rates, which ASP
does not write; these diagnostics use concentrations only (dX/dCO, so dilution cancels). Decker-value decks shown;
the observation-matched variants differ by a few percent.

Phenolics remaining unoxidised at the end of the run (%; sum of the mechanism's phenolic species, ppb):

| | WF1 | WF2 | Dark | Castle | Cow |
|---|---|---|---|---|---|
| F0AM (Decker) | 69 | 48 | 61 | (diluted to background; no value) | 8 |
| baseline | 90 | 88 | 95 | 81 | 54 |
| CB6r5 | 91 | 86 | 94 | 73 | 54 |
| CRACMM2 / 3 | 93 / 93 | 92 / 93 | 97 / 97 | 89 / 89 | 73 / 73 |
| GCHEM | 72 | 85 | 93 | 4 | 3 |
| MCM331 | 84 | 81 | 90 | 68 | 53 |
| MOZT1 | 94 | 90 | 93 | 94 | 90 |
| SAPRC07TC / TIC | 86 / 86 | 80 / 80 | 92 / 92 | 70 / 69 | 43 / 42 |

WF2 NOz split (% of NOz; PNs include PNA):

| | sunset PNs | sunrise PNs | sunrise HNO3 | sunrise nitrophenolics |
|---|---|---|---|---|
| F0AM (Decker) | 71 +- 6 | 17 +- 2 | 31 +- 1 | 29 +- 1 |
| ASP, 9 mechanisms | 45-80 (66-80 without MOZT1) | 25-69 | 15-72 | MCM331 15, CB6r5 14, SAPRC07 25, GCHEM 0 (others: not explicit) |

NOx + HONO remaining at sunrise: Decker 13-57 % across the overnight runs; ASP WF2 50-75 %, Dark 53-89 %, Cow 27-68 %.

Reading: the daytime NOz (PAN-dominated at sunset) agrees, but overnight the ASP mechanisms oxidise phenolics less
than Decker's MCM + expanded phenolic chemistry, so less NO2 goes to nitrophenolics and NO3 products, PANs stay the
main NOz reservoir and more NOx remains at sunrise. MCM331 (explicit catechols, without Decker's phenolic updates) and
SAPRC07 come closest; MOZT1 and CRACMM oxidise least. GCHEM removes phenolics fastest but its NPHEN stays ~0.

## Phenolics vs. observations (`compare_phenolics.py`)

Archived UW I- CIMS plume-centre dX/dCO (ppb/ppm). Methylcatechol and nitrophenolics, which Decker also compared, are
not in the archived files (the Twin Otter GCxGC-TOFMS file has none of these species either).

* **Castle** (initialised from transect 1; ages 170-1660 s): observed phenol 0.66 -> 0.87, catechol 1.33 -> 1.23,
  cresol 0.11 -> 0.08; the measured sum stays at 2.1-2.4 (no detectable loss in 25 min, 30 % calibration uncertainty).
  Modelled phenol stays at 0.63-0.66 in all mechanisms; the mechanisms' phenolic totals lose 3-10 %; MCM331 catechol
  falls 1.29 -> 1.01 (-22 %, observed -8 %).
* **Cow** (ages 6900-8600 s, ERs): modelled phenol 1.8-2.0 vs. observed 0.58-0.64 (factor ~3, as Decker found);
  MCM331 catechol 0.52-0.62 vs. observed 0.59-0.76 (agrees, as Decker found); MCM331 cresol 0.13 vs. 0.03-0.04
  (Decker: factor 10 high with their cresol ER).

The N budget closes to within 0-16 % of NOz (residual = particle nitrate + ungrouped N species). ASP's PN group
excludes HO2NO2/PNA, so the script adds it back (Decker counts PANs + PNA). Earlier MCM331 `NitrateGroups.in` files
listed **HCN** as an alkyl nitrate; `make_nitrate_groups.py` now drops the nitriles HCN and CH3CN in every mechanism
and all 15 MCM331 decks were regenerated (only the `dTotANs/dCO` output changes; concentrations are byte-identical,
checked on Decker_WF2_MCM331). The script still subtracts nitriles if an older deck lists them.
