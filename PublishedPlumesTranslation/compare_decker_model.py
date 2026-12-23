#!/usr/bin/env python3
"""Compare ASP runs of the Decker cases with the model results that Decker et al. (2021) report in the text
(F0AM / MCM v3.3.1 + phenolic chemistry), using diagnostics that can be computed from ASP's concentration output:

  1. phenolics remaining unoxidised at the end of the run (Sect. 3.3.1, Fig. S15): WF1 69 %, WF2 48 %, Dark 61 %,
     Cow 8 % (at sunrise), Castle ~0 (depleted within 2.6 h);
  2. NOx (+ HONO, which Decker counts as NOx) remaining at sunrise in the overnight runs: 13-57 % (abstract);
  3. WF2 NOz partitioning (Sect. 3.4.1, Fig. 10): at sunset PANs + PNA 71 +- 6 % of NOz (PANs 51 +- 6 %); at sunrise
     PANs + PNA 17 +- 2 %, HNO3 31 +- 1 %, nitrophenolics 29 +- 1 %.

All quantities are excess mixing ratios normalised to excess CO (Decker's backgrounds), so dilution cancels.
Phenolics are summed in ppb of the mechanism's emitted phenolic species (not carbon-weighted).  NOz in ASP:
peroxynitrates (TotPNs) and alkyl nitrates (TotANs) are ASP's own per-mechanism groups (EnhanceRatios.txt);
nitrophenolics only where the mechanism has them explicitly; 'residual' = initial (NOx + HONO) excess - NOx - HONO -
identified NOz, i.e. particle nitrate plus any N species not in the groups (deposition is off, so N is conserved).

    python3 compare_decker_model.py <runs_root> [--out <dir>]
"""
import argparse, os, re, sys
import numpy as np, pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import compare_decker as C                                       # noqa: E402
from build_plume_decks import DECKER, OBS_SUFFIX, hours          # noqa: E402
sys.path.insert(0, os.path.join(HERE, '..', 'WilliamsFlatsTranslation'))
import build_williamsflats_decks as W                            # noqa: E402

DECKS = os.path.join(HERE, '..', 'InorganicInputDecks')
PHENOLICS = {'baseline': ['PHEN', 'CSL'], 'CB6r5': ['CRES', 'CAT1'], 'CRACMM2': ['PHEN', 'CSL'], 'CRACMM3': ['PHEN', 'CSL'],
             'GCHEM': ['PHEN', 'CSL'], 'MCM331': ['PHENOL', 'CRESOL', 'CATECHOL', 'MCATECHOL', 'CSL'], 'MOZT1': ['PHENOL', 'CRESOL'],
             'SAPRC07TC': ['CRES'], 'SAPRC07TIC': ['CRES']}
NITROPHENOLICS = {'CB6r5': ['CRON'], 'GCHEM': ['NPHEN'], 'SAPRC07TC': ['NPHE'], 'SAPRC07TIC': ['NPHE'],
                  'MCM331': ['NPHENOH', 'NCRESOH', 'NCATECHOL', 'MNCATECH', 'DNPHEN']}
DECKER_PHEN = {'WF1': 0.69, 'WF2': 0.48, 'Dark': 0.61, 'Cow': 0.08, 'Castle': np.nan}   # Castle: diluted to background, no value
PNA = ('HNO4', 'HO2NO2', 'PNA')          # peroxynitric acid: Decker counts 'PANs and PNA'; ASP's PN group excludes it
NITRILES = ('HCN', 'CH3CN')              # not organic nitrates; removed if a deck's AN group contains them


def group(deck, kind):
    p = os.path.join(DECKS, deck, 'NitrateGroups.in')
    if not os.path.exists(p):
        return set()
    return {l.split(';')[1].strip() for l in open(p, encoding='latin-1') if l.startswith(kind + ' ')}


def solar_events(deck, start_h, run_s):
    """model times (s) of the first sunset and the following sunrise (SZA crossing 90 deg) from the deck's table"""
    rows = W.photo_rows(os.path.join(DECKS, deck, 'PhotoRates.in'))
    t = np.array([r[0] for r in rows] * 2) + np.repeat([0, 24], len(rows))
    z = np.array([r[1] for r in rows] * 2)
    ts = (t - start_h) * 3600.0
    ok = (ts >= 0) & (ts <= run_s + 3600)
    ts, z = ts[ok], z[ok]
    sunset = sunrise = None
    for i in range(1, len(ts)):
        if z[i - 1] < 90 <= z[i] and sunset is None:
            sunset = ts[i - 1] + (90 - z[i - 1]) / (z[i] - z[i - 1]) * (ts[i] - ts[i - 1])
        if z[i - 1] >= 90 > z[i] and (sunset is not None or z[0] >= 90):
            sunrise = ts[i - 1] + (90 - z[i - 1]) / (z[i] - z[i - 1]) * (ts[i] - ts[i - 1])
            break
    if z[0] >= 90 and sunset is None:
        sunset = 0.0
    return sunset, sunrise


def at(t, y, tt):
    return float(np.interp(tt, t, y))


def analyse(run, case, mech):
    base = case.replace(OBS_SUFFIX, '')
    cfg = DECKER[base]
    g = C.read_gas(run)
    e = pd.read_csv(os.path.join(run, 'OutputFiles', 'EnhanceRatios.txt'), sep=r'\s+').astype(float)
    e = e.iloc[1:].reset_index(drop=True)
    t = g.Time.to_numpy(float)
    dco = g.CO.to_numpy(float) - cfg['bg']['CO']
    out = dict(case=case, mech=mech)
    deck = os.path.basename(run)
    s_set, s_rise = solar_events(deck, hours(cfg['start']), t[-1])
    out.update(sunset_h=s_set / 3600 if s_set is not None else np.nan, sunrise_h=s_rise / 3600 if s_rise is not None else np.nan,
               end_h=t[-1] / 3600)
    # 1. phenolics remaining (dilution-corrected)
    ph = [s for s in PHENOLICS[mech] if s in g]
    p = g[ph].sum(axis=1).to_numpy(float) / dco
    out['phenolics_remaining'] = p[-1] / p[0]
    out['phenolics_species'] = '+'.join(ph)
    # 2. NOx (+HONO) remaining
    te = e.Time.to_numpy(float)
    noxh = (e['dNOx/dCO'] + e['dHONO/dCO']).to_numpy(float)
    out['NOx_remaining_end'] = noxh[-1] / noxh[0]
    if s_rise is not None and s_rise <= te[-1] + 1:
        out['NOx_remaining_sunrise'] = at(te, noxh, min(s_rise, te[-1])) / noxh[0]
    # 3. NOz split
    npn = [s for s in NITROPHENOLICS.get(mech, []) if s in g]
    pna = [s for s in PNA if s in g]
    bad_an = [s for s in NITRILES if s in group(deck, 'AN') and s in g]
    out['AN_nitriles_removed'] = '+'.join(bad_an)
    nem = lambda names: g[names].sum(axis=1).to_numpy(float) / dco if names else np.zeros_like(t)   # backgrounds ~0
    pna_n, an_bad = nem(pna), nem(bad_an)
    nph = g[npn].sum(axis=1).to_numpy(float) / dco if npn else None
    for label, tt in (('sunset', s_set), ('sunrise', s_rise), ('end', te[-1])):
        if tt is None or tt > te[-1] + 1:
            continue
        tt = min(tt, te[-1])
        f = lambda c: at(te, e[c].to_numpy(float), tt)
        noz = noxh[0] - (f('dNOx/dCO') + f('dHONO/dCO'))
        parts = dict(PNs=f('dTotPNs/dCO') + at(t, pna_n, tt), HNO3=f('dHNO3/dCO'),
                     ANs=f('dTotANs/dCO') - at(t, an_bad, tt), NO3_N2O5=f('dNO3/dCO') + 2 * f('dN2O5/dCO'),
                     nitrophenolics=at(t, nph, tt) if nph is not None else np.nan)
        parts['residual'] = noz - np.nansum(list(parts.values()))
        for k, v in parts.items():
            out['%s_%s_frac_NOz' % (label, k)] = v / noz if noz > 0 else np.nan
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('runs_root')
    ap.add_argument('--out', default=HERE)
    a = ap.parse_args()
    rows = []
    for case in C.CASES:
        for mech in C.MECHS:
            run = os.path.join(a.runs_root, 'Decker_%s' % case + ('' if mech == 'baseline' else '_' + mech))
            if os.path.isdir(os.path.join(run, 'OutputFiles')):
                rows.append(analyse(run, case, mech))
    r = pd.DataFrame(rows)
    r.to_csv(os.path.join(a.out, 'model_vs_decker_model.csv'), index=False, float_format='%.4g')
    pd.set_option('display.width', 250)
    pct = lambda v: '' if v != v else '%.0f' % (100 * v)
    print('== Phenolics remaining at end of run (%)')
    t = r.pivot(index='mech', columns='case', values='phenolics_remaining').reindex(C.MECHS)[C.CASES]
    print(pd.concat([t, pd.DataFrame([{c: DECKER_PHEN[c.replace(OBS_SUFFIX, '')] for c in C.CASES}], index=['F0AM (Decker)'])]).map(pct).to_string())
    print('\n== NOx + HONO remaining at sunrise (%) [Decker: 13-57 % across the overnight runs]')
    oc = [c for c in C.CASES if c.replace(OBS_SUFFIX, '') in ('WF2', 'Dark', 'Cow')]
    print(r.pivot(index='mech', columns='case', values='NOx_remaining_sunrise').reindex(C.MECHS)[oc].map(pct).to_string())
    for label, ref in (('sunset', 'PNs 71+-6 (PANs 51+-6)'), ('sunrise', 'PNs 17+-2, HNO3 31+-1, nitrophenolics 29+-1')):
        for case in ('WF2', 'WF2' + OBS_SUFFIX):
            cols = [c for c in r.columns if c.startswith(label + '_') and c.endswith('_frac_NOz')]
            x = r[r.case == case].set_index('mech')[cols].reindex(C.MECHS)
            x.columns = [c[len(label) + 1:-len('_frac_NOz')] for c in cols]
            print('\n== %s NOz split at %s (%% of NOz)  [Decker WF2: %s]' % (case, label, ref))
            print(x.map(pct).to_string())


if __name__ == '__main__':
    main()
