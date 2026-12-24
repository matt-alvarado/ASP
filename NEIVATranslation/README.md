# NEIVATranslation: MCE-dependent decks from NEIVAv1.0

NEIVAv1.0 (Shahid et al., GMD 17, 7679, 2024; please cite) Integrated emission factors -> ASP decks as a function of modified combustion efficiency.

    python3 build_neiva_decks.py --type "temperate forest" --mce 0.80 0.975 0.025 --template Williams
    python3 coverage.py                        # route/mass coverage of the fire type
    python3 plot_mce_enhancement.py <runs_root> out.png

Files: `neiva_data.py` (CSV/SQL reader), `neiva_map.py` (compound -> deck species), `mce_fit.py` (EF vs MCE), `build_neiva_decks.py`, `coverage.py`, `plot_mce_enhancement.py`.

Method
* Total emitted carbon (CO+CO2) is fixed at the Williams template value (~148,300 ppbC); CO = dC (1-MCE), CO2 = dC MCE (carbon balance). `--fix-dCO` fixes dCO instead (carbon then scales as 1/(1-MCE)). The header initial-CO value is updated per deck.
* Other species: carbon-normalised EF y (g/gC) per study column, linear fit vs MCE (log-linear for OA, BC) if n>=10, span>=0.05, p<0.10 and leave-one-out beats the mean; otherwise the mean y (no MCE dependence). OA is not significant for temperate forest and uses the mean.
* Lumped NEIVA rows are apportioned to member compounds. Routes: explicit deck species; baseline lumps (carbon-conserving); other identified NMOG -> IVOC bins by log10 C* (mass-conserving; C* >= 1e6 ug/m3 all land in IVOC9); halogenated/inorganic skipped.
* Template's unidentified-NMOG pool (gas IVOC3-7) is kept as a constant multiple of NEIVA identified NMOG (`--no-unid-scale` to keep it per unit dCO instead).
* Species without NEIVA data (H2, CH4, PAN, PPN, HCN, H2O2, HNO3, 1-propanol) keep the template value. Salts NH4Cl/NH4NO3/KCl/K2SO4 from the NEIVA ions; Nt scales with aerosol mass.
* Temperate-forest data cover MCE 0.781-0.968; the 0.975 deck is an extrapolation (BC especially). Each deck has NEIVA_PROVENANCE.txt and NEIVA_SPECIES_MAPPING.csv.
* Completeness check (`InorganicInputDecks/mapping_check.py`): every species with a fire excess in the template deck must be set
  from NEIVA or be listed in `TEMPLATE_KEPT` with a reason (Trace, H2, CH4, HCN, NPROPOL, PAN keep the template value).
  A species whose MCE fit is <= 0 at a deck's MCE now gets zero excess. Before this fix such species kept the Williams template
  value: Propane and n-Butane at MCE 0.950, and 13 species at 0.975 (MEOH 165 ppb, Acetaldehyde 57, Ethane 53, MGLY 45, MEK 15,
  Acetone 12, Propane 18, n-Butane 10, Butanal, Propanal, ETOH, butenes, BALD). The 0.950 and 0.975 decks were rebuilt;
  0.800-0.925 are unchanged. Model results for the two rebuilt decks predate the fix.
