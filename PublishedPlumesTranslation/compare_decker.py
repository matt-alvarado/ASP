#!/usr/bin/env python3
"""Compare ASP runs of the Decker_<CASE>[_<MECH>] decks with the FIREX-AQ observations and with the published
F0AM/MCM model (Decker et al. 2021, SI Table S7: model - observation differences at the constraining transects).

    python3 compare_decker.py <runs_root> [--out <dir>]

<runs_root>/<deck>/OutputFiles/GasOut{1,2,3}.txt are read.  Plume age of each observed transect = transect time
(plume_obs.csv) - Decker's estimated emission time of that transect (SI Table S2), as in the paper.  The model is
interpolated to those ages.  Statistics follow Table S7: mean and median of |model - obs| in ppbv and in percent of obs.
Writes model_vs_obs.csv (per transect) and stats_vs_decker.csv (per case, mechanism, species).
"""
import argparse, os, sys
import numpy as np, pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
MECHS = ['baseline', 'CB6r5', 'CRACMM2', 'CRACMM3', 'GCHEM', 'MCM331', 'MOZT1', 'SAPRC07TC', 'SAPRC07TIC']
SPECIES = ['CO', 'NO2', 'NO', 'O3', 'HONO']
ALIASES = {'HONO': ['HONO', 'HNO2'], 'NO2': ['NO2'], 'NO': ['NO'], 'O3': ['O3'], 'CO': ['CO']}

# Decker et al. (2021) SI Table S2: estimated emission time (UTC) of the plume centre of each transect, in order
# (seconds after 00 UTC of the aircraft file date; +86400 = next UTC day)
D = 86400
EMIT = {'WF1': ['23:01:04', '22:46:13', '22:43:11', '22:33:25', '22:13:04', '21:58:06', '21:51:34', '21:37:17', '21:13:38', '20:55:25'],
        'WF2': ['+00:36:01', '+00:18:18', '+00:09:45', '23:53:59', '23:29:05', '23:24:59', '23:14:38', '22:50:45', '22:41:39'],
        'Castle': ['+01:01:41', '+00:59:58', '+00:59:55', '+00:52:11'],
        'Cow': ['+01:30:59', '+01:27:45', '+01:30:34']}
sys.path.insert(0, HERE)
from build_plume_decks import DECKER, OBS_SUFFIX  # noqa: E402
BG = {c: v['bg'] for c, v in DECKER.items()}
BG.update({c + OBS_SUFFIX: v for c, v in list(BG.items())})
OBS_CASE = {'WF1': 'WF1', 'WF2': 'WF2', 'Dark': 'WF2', 'Castle': 'Castle', 'Cow': 'Cow'}
OBS_CASE.update({c + OBS_SUFFIX: v for c, v in list(OBS_CASE.items())})
CASES = [c + v for v in ('', OBS_SUFFIX) for c in ('WF1', 'WF2', 'Dark', 'Castle', 'Cow')]
# Decker et al. (2021) SI Table S7: F0AM model vs observations, (avg ppbv, median ppbv, avg %, median %)
S7 = {'Castle': {'CO': (80.5, 69.9, 6.8, 6.5), 'NO2': (0.5, 0.4, 15.8, 6.8), 'NO': (0.3, 0.2, 54.9, 47.6), 'O3': (1.6, 1.7, 2.0, 2.1),
                 'HONO': (0.3, 0.4, 21.6, 21.8)},
      'WF1': {'CO': (307.4, 328.2, 13.1, 11.7), 'NO2': (2.0, 2.0, 126.1, 32.2), 'NO': (0.4, 0.1, 944.6, 99.8), 'O3': (6.1, 6.3, 6.5, 6.2),
              'HONO': (0.9, 0.8, 961.4, 53.3)},
      'WF2': {'CO': (243.1, 243.1, 4.1, 4.2), 'NO2': (2.0, 2.0, 5.0, 5.1), 'NO': (1.0, 1.0, 43.7, 40.5), 'O3': (3.4, 3.4, 29.7, 27.2),
              'HONO': (3.4, 3.4, 16.9, 18.8)},
      'Cow': {'CO': (37.8, 39.7, 2.8, 2.8), 'NO2': (1.4, 0.9, 12.0, 8.3), 'NO': (0.1, 0.1, 100.0, 100.0), 'O3': (0.4, 0.3, 0.8, 0.8),
              'HONO': (0.5, 0.4, 5.5, 6.6)}}


def sec(s):
    plus = s.startswith('+')
    h, m, x = (int(v) for v in s.lstrip('+').split(':'))
    return h * 3600 + m * 60 + x + (D if plus else 0)


def obs_ages():
    o = pd.read_csv(os.path.join(HERE, 'plume_obs.csv'))
    out = []
    for case, em in EMIT.items():
        t = o[o.case == case].sort_values('t').reset_index(drop=True)
        assert len(t) == len(em), (case, len(t), len(em))
        t['transect'] = np.arange(1, len(t) + 1)
        t['age_decker_s'] = t.t - np.array([sec(e) for e in em])
        out.append(t)
    return pd.concat(out, ignore_index=True)


def read_fixed(path, width=16):
    """ASP GasOut files: 16-character fixed-width fields (an overflowed field, '****', becomes NaN)"""
    L = open(path, encoding='latin-1').read().split('\n')
    names = L[0].split()
    rows = []
    for l in L[1:]:
        if not l.strip():
            continue
        f = [l[i * width:(i + 1) * width] for i in range(len(names))]
        rows.append([float(v) if v.strip() and '*' not in v else np.nan for v in f])
    return pd.DataFrame(rows, columns=names)


def read_gas(run):
    d = os.path.join(run, 'OutputFiles')
    parts = []
    for f in ('GasOut1.txt', 'GasOut2.txt', 'GasOut3.txt'):
        p = os.path.join(d, f)
        if os.path.exists(p):
            x = read_fixed(p)
            parts.append(x if not parts else x.drop(columns=[c for c in x.columns if c == 'Time']))
    g = pd.concat(parts, axis=1)
    return g.iloc[1:].reset_index(drop=True)      # first row is the initial state before the first step


def pick(g, sp):
    for a in ALIASES[sp]:
        if a in g.columns:
            return g[a].to_numpy(float)
    return None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('runs_root')
    ap.add_argument('--out', default=HERE)
    a = ap.parse_args()
    obs = obs_ages()
    rows = []
    for case in CASES:
        o = obs[obs.case == OBS_CASE[case]]
        for mech in MECHS:
            deck = 'Decker_%s' % case + ('' if mech == 'baseline' else '_' + mech)
            run = os.path.join(a.runs_root, deck)
            if not os.path.isdir(os.path.join(run, 'OutputFiles')):
                continue
            g = read_gas(run)
            t = g.Time.to_numpy(float)
            for _, r in o.iterrows():
                rec = dict(case=case, mech=mech, transect=int(r.transect), age_s=r.age_decker_s)
                for sp in SPECIES:
                    y = pick(g, sp)
                    rec['model_' + sp] = float(np.interp(r.age_decker_s, t, y)) if y is not None and r.age_decker_s <= t[-1] else np.nan
                    rec['obs_' + sp] = r[sp]
                rows.append(rec)
    mv = pd.DataFrame(rows)
    # normalised excess mixing ratios dX/dCO with Decker's backgrounds (SI Table S3): insensitive to which part of
    # the plume the "centre" average samples (dilution cancels to first order)
    for sp in SPECIES[1:]:
        bgx = mv.case.map(lambda c: BG[c][sp]); bgc = mv.case.map(lambda c: BG[c]['CO'])
        for k in ('model', 'obs'):
            mv['%s_d%s/dCO' % (k, sp)] = (mv['%s_%s' % (k, sp)] - bgx) / (mv['%s_CO' % k] - bgc)
    mv.to_csv(os.path.join(a.out, 'model_vs_obs.csv'), index=False, float_format='%.5g')
    st = []
    for (case, mech), g in mv.groupby(['case', 'mech'], sort=False):
        for sp in SPECIES:
            d = (g['model_' + sp] - g['obs_' + sp]).abs()
            pc = 100 * d / g['obs_' + sp].abs()
            ok = d.notna()
            ref = S7.get(OBS_CASE[case] if not case.startswith('Dark') else None, {}).get(sp, (np.nan,) * 4)
            st.append(dict(case=case, mech=mech, species=sp, n=int(ok.sum()), avg_ppb=d[ok].mean(), med_ppb=d[ok].median(),
                           avg_pct=pc[ok].mean(), med_pct=pc[ok].median(), mean_bias_ppb=(g['model_' + sp] - g['obs_' + sp])[ok].mean(),
                           decker_avg_ppb=ref[0], decker_med_ppb=ref[1], decker_avg_pct=ref[2], decker_med_pct=ref[3]))
            if sp != 'CO':
                m_, o_ = g['model_d%s/dCO' % sp], g['obs_d%s/dCO' % sp]
                st[-1].update(model_nemr_mean=m_.mean(), obs_nemr_mean=o_.mean(), nemr_bias=(m_ - o_).mean(), nemr_mae=(m_ - o_).abs().mean())
    st = pd.DataFrame(st)
    st.to_csv(os.path.join(a.out, 'stats_vs_decker.csv'), index=False, float_format='%.4g')
    pd.set_option('display.width', 220)
    for sp in SPECIES:
        t = st[st.species == sp].pivot(index='mech', columns='case', values='avg_ppb').reindex(MECHS)
        ref = pd.Series({c: S7[c][sp][0] for c in S7}, name='F0AM (Decker)')
        print('\n== %s: mean |model - obs| (ppbv)' % sp)
        print(pd.concat([t, ref.to_frame().T]).round(2).to_string())
    for sp in SPECIES[1:]:
        t = st[st.species == sp].pivot(index='mech', columns='case', values='nemr_bias').reindex(MECHS)
        o = st[(st.species == sp) & (st.mech == 'baseline')].set_index('case').obs_nemr_mean
        print('\n== d%s/dCO: mean (model - obs), ppb/ppb  [obs mean in last row]' % sp)
        print(pd.concat([t, o.rename('obs mean').to_frame().T]).map(lambda v: '%.4f' % v if v == v else '').to_string())


if __name__ == '__main__':
    main()
