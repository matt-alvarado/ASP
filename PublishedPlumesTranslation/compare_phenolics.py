#!/usr/bin/env python3
"""Phenolics in the Castle and Cow runs vs. the NOAA Twin Otter UW I- CIMS plume-centre observations
(Decker et al. 2021 Sect. 2.4.3, Figs. S5-S6, S9-S10).

Archived observations (FIREXAQ-UWCIMS_N48_*_R0.ict) are the C6H6O ("phenol"), C6H6O2 ("catechol") and C7H8O
("cresol") sums, 30 % calibration uncertainty.  Methylcatechol and the nitrophenolics Decker also compared are not in
the archived file.  Everything is compared as dX/dCO (ppbv per ppmv CO, Decker's backgrounds), so dilution cancels.

  phenol      the mechanism's phenol species (baseline, CRACMM, GCHEM: PHEN; MOZT1, MCM331: PHENOL);
              CB6r5 and SAPRC07 have no separate phenol (CRES = all phenols);
  catechol    MCM331 CATECHOL; cresol: MCM331 CRESOL (all other mechanisms lump them);
  phenolics   all of the mechanism's phenolic species (as compare_decker_model.PHENOLICS) vs. the measured sum
              phenol + catechol + cresol.  The model total also contains unmeasured guaiacols, methylcatechol and
              methoxycatechol (about 1.4 ppb/ppm of emission), so compare its *decay*: for Castle, which starts from the
              first transect, the 'remaining' columns give each total relative to its value at the first transect.

    python3 compare_phenolics.py <runs_root> [--out <dir>]     -> phenolics_vs_obs.csv
"""
import argparse, os, sys
import numpy as np, pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import compare_decker as C                                    # noqa: E402
from compare_decker_model import PHENOLICS                    # noqa: E402
from build_plume_decks import DECKER, OBS_SUFFIX              # noqa: E402

PHENOL = {'baseline': 'PHEN', 'CRACMM2': 'PHEN', 'CRACMM3': 'PHEN', 'GCHEM': 'PHEN', 'MOZT1': 'PHENOL', 'MCM331': 'PHENOL'}
SINGLE = {'catechol': {'MCM331': 'CATECHOL'}, 'cresol': {'MCM331': 'CRESOL'}}
CASES = ['Castle', 'Castle' + OBS_SUFFIX, 'Cow', 'Cow' + OBS_SUFFIX]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('runs_root')
    ap.add_argument('--out', default=HERE)
    a = ap.parse_args()
    obs = C.obs_ages()
    rows = []
    for case in CASES:
        base = case.replace(OBS_SUFFIX, '')
        bg = DECKER[base]['bg']['CO']
        o = obs[obs.case == base].sort_values('age_decker_s')
        o_dco = o.CO - bg
        o_n = {k: (o['%s_ppt' % k] / o_dco).to_numpy() for k in ('phenol', 'catechol', 'cresol')}
        o_n['phenolics'] = o_n['phenol'] + o_n['catechol'] + o_n['cresol']
        for mech in C.MECHS:
            run = os.path.join(a.runs_root, 'Decker_%s' % case + ('' if mech == 'baseline' else '_' + mech))
            if not os.path.isdir(os.path.join(run, 'OutputFiles')):
                continue
            g = C.read_gas(run)
            t = g.Time.to_numpy(float)
            dco = g.CO.to_numpy(float) - bg
            nem = lambda names: np.interp(o.age_decker_s, t, 1000 * g[names].sum(axis=1).to_numpy(float) / dco)
            m = {'phenolics': nem([s for s in PHENOLICS[mech] if s in g])}
            if mech in PHENOL:
                m['phenol'] = nem([PHENOL[mech]])
            for k, d in SINGLE.items():
                if mech in d:
                    m[k] = nem([d[mech]])
            for i, (_, r) in enumerate(o.iterrows()):
                rec = dict(case=case, mech=mech, transect=int(r.transect), age_s=r.age_decker_s)
                for k in ('phenol', 'catechol', 'cresol', 'phenolics'):
                    rec['obs_' + k] = o_n[k][i]
                    rec['model_' + k] = m[k][i] if k in m else np.nan
                rec['obs_phenolics_remaining'] = o_n['phenolics'][i] / o_n['phenolics'][0]
                rec['model_phenolics_remaining'] = m['phenolics'][i] / m['phenolics'][0]
                rows.append(rec)
    d = pd.DataFrame(rows)
    d.to_csv(os.path.join(a.out, 'phenolics_vs_obs.csv'), index=False, float_format='%.4g')
    pd.set_option('display.width', 250)
    for case in CASES:
        x = d[d.case == case]
        print('\n== %s: dX/dCO (ppbv/ppmv) at the transects [obs | model]' % case)
        o1 = x[x.mech == 'baseline'][['transect', 'age_s', 'obs_phenol', 'obs_catechol', 'obs_cresol', 'obs_phenolics', 'obs_phenolics_remaining']]
        print(o1.round(3).to_string(index=False))
        for k in ('phenol', 'phenolics_remaining'):
            p = x.pivot(index='mech', columns='transect', values='model_' + k).reindex(C.MECHS).dropna(how='all')
            print('-- model %s' % k)
            print(p.round(3).to_string())
        for k in ('catechol', 'cresol'):
            p = x[x.mech == 'MCM331'][['transect', 'model_' + k]].set_index('transect').T
            print('-- MCM331 %s: %s' % (k, ' '.join('%.3f' % v for v in p.values[0])))


if __name__ == '__main__':
    main()
