#!/usr/bin/env python3
"""ASP Lagrangian-parcel decks for wildfire plumes with published box-model results.

Decker et al. (2021, ACP 21, 16293; doi:10.5194/acp-21-16293-2021): F0AM/MCM v3.3.1 box model of four FIREX-AQ
plumes (WF1, WF2, Castle, Cow) and a photolysis-off WF2 twin (Dark).  For each case this writes

  InorganicInputDecks/Decker_<CASE>/           baseline mechanism (RACM2-derived, as Williams/)
  InorganicInputDecks/Decker_<CASE>_<MECH>/    CB6r5, CRACMM2, CRACMM3, GCHEM, MCM331, MOZT1, SAPRC07TC, SAPRC07TIC

    TUV_DIR=/path/to/TUV/V5.4 python3 build_plume_decks.py [--cases WF1 Castle ...] [--no-mech]

Inputs (see README.md for the full list of choices):
  * initial and background CO, NO, NO2, HONO, O3, the dilution rate k_dil, emission (start) times, run lengths and
    plume-centre jNO2 attenuation: Decker et al. (2021) Sect. 2.3 and SI Tables S2, S3, S5;
  * BBVOCs: ponderosa pine emission ratios (ponderosa_er.csv, ponderosa_er.py) x the initial excess CO (Decker Eq. 1);
    BBVOC backgrounds are zero, as in Decker;
  * T, P, RH and the initial smoke size distribution: FIREX-AQ plume-centre observations (plume_obs.csv, extract_obs.py);
  * photolysis: TUV 5.4 clear-sky table (PhotoRatesTUV/make_photorates.py) at the fire and plume altitude, every
    column multiplied by the plume-centre attenuation factor (Dark: 0);
  * dilution: constant first-order k_dil, via a negative ASP mixing parameter (T_mix = 1/k_dil; common_ASP asp_v2.2.2).
"""
import argparse, csv, math, os, re, shutil, subprocess, sys
from collections import OrderedDict

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, '..')
DECKS = os.path.join(ROOT, 'InorganicInputDecks')
sys.path[:0] = [os.path.join(ROOT, 'WilliamsFlatsTranslation'), os.path.join(ROOT, 'NEIVATranslation')]
import build_williamsflats_decks as W   # noqa: E402  (deck I/O, mechanism and organic-aerosol mapping rules)
import ponderosa_er as PER              # noqa: E402

MECHS = W.MECHS
TEMPLATE = 'Williams'                     # baseline mechanism deck; mechanism decks start from Williams_<MECH>
SMOKE_COMPOSITION = 'WilliamsFlats'       # FIREX-AQ smoke-mode composition (SAM-ASP-TUV Williams Flats deck)
NO_DEPOSITION_KM = 1000.0                 # 'inversion height' for deposition: plumes aloft, no deposition (as Decker)

# Decker et al. (2021): SI Table S2 (emission time of the youngest sampled smoke = model start), Table S3 (backgrounds,
# k_dil), Table S5 (initial values), Sect. 2.3 (run lengths) and 2.3.2 (plume-centre jNO2 attenuation).
DECKER = OrderedDict([
    ('WF1', dict(obs='WF1', date='2019-08-07', start='23:01:04', run_min=240, j_factor=0.04, kdil=11.7e-5,
                 init=dict(CO=8259., NO=28.0, NO2=7.0, HONO=8.0, O3=53.9), bg=dict(CO=89., NO=0.0, NO2=0.0, HONO=0.0, O3=96.25),
                 site='williams_flats')),
    ('WF2', dict(obs='WF2', date='2019-08-08', start='00:36:01', run_min='sunrise', j_factor=0.04, kdil=1.6e-5,
                 init=dict(CO=8329., NO=57.0, NO2=0.0, HONO=30.0, O3=38.3), bg=dict(CO=80., NO=0.0, NO2=0.1, HONO=0.0, O3=84.2),
                 site='williams_flats')),
    ('Dark', dict(obs='WF2', date='2019-08-08', start='00:36:01', run_min='sunrise', j_factor=0.0, kdil=1.6e-5,
                  init=dict(CO=8329., NO=57.0, NO2=0.0, HONO=30.0, O3=38.3), bg=dict(CO=80., NO=0.0, NO2=0.1, HONO=0.0, O3=84.2),
                  site='williams_flats')),
    ('Castle', dict(obs='Castle', date='2019-08-22', start='01:01:41', run_min=156, j_factor=0.71, kdil=46.0e-5,
                    init=dict(CO=1954., NO=8.4, NO2=3.6, HONO=3.0, O3=81.3), bg=dict(CO=124., NO=0.0, NO2=0.1, HONO=0.0, O3=90.0),
                    site='castle', phenolics_from_obs=True)),
    ('Cow', dict(obs='Cow', date='2019-08-29', start='01:30:59', run_min='sunrise', j_factor=0.66, kdil=7.6e-5,
                 init=dict(CO=2618., NO=16.8, NO2=4.2, HONO=22.5, O3=43.2), bg=dict(CO=70., NO=0.0, NO2=0.06, HONO=0.0, O3=60.7),
                 site='cow')),
])
# TUV sites: fire location and approximate ground elevation (km asl); the J-values are taken at the observed plume altitude.
SITES = {'williams_flats': dict(name='Williams Flats Fire, WA', lat=47.94, lon=-118.62, ground_km=0.66),
         'castle': dict(name='Castle Fire, AZ (Kaibab Plateau)', lat=36.53, lon=-112.23, ground_km=2.5),
         'cow': dict(name='204 Cow Fire, OR (Malheur NF)', lat=44.26, lon=-118.20, ground_km=1.7)}
P_STP, T_STP = 1013.0, 273.0
OBS_SUFFIX = 'obs'   # observation-matched variants: Decker_<CASE>obs[_<MECH>]

# Phenolics measured by the Twin Otter UW I- CIMS (archived as phenol, catechol and cresol sums, ppt) and the
# ponderosa_er.csv rows they replace when a case is initialised from observations (Decker 2021 Sect. 2.4.3: Castle).
# Methylcatechol (C7H8O2) and the nitrophenolics are not in the archived file; methylcatechol keeps Decker's ER.
OBS_PHENOLICS = {'phenol_ppt': 'Phenol', 'catechol_ppt': 'catechol (Decker et al. 2021)', 'cresol_ppt': 'Phenol, 2-methyl'}

# Baseline species that the Williams-derived mapping tables do not list (the Williams Flats deck had none of them),
# mapped with each family's existing conventions (per mole unless a carbon split is given; see README).
EXTRA_MAP = {
    'CB6r5': {'CSL': [(1.0, 'CRES')], 'MVK': [(1.0, 'ISPD')], 'MCR': [(1.0, 'ISPD')],
              '2-Butenal': [(1.0, 'ALDX'), (2.0, 'PAR')], 'HC8': [(8.0, 'PAR')]},
    'CRACMM2': {'CSL': [(1.0, 'CSL')], 'MVK': [(1.0, 'MVK')], 'MCR': [(1.0, 'MACR')], '2-Butenal': [(1.0, 'ALD')],
                'HC8': [(1.0, 'HC10')]},
    'GCHEM': {'CSL': [(1.0, 'CSL')], 'MVK': [(1.0, 'MVK')], 'MCR': [(1.0, 'MACR')], '2-Butenal': [(1.0, 'RCHO')],
              'HC8': [(1.0, 'ALK4')]},
    'MOZT1': {'CSL': [(1.0, 'CRESOL')], 'MVK': [(1.0, 'MVK')], 'MCR': [(1.0, 'MACR')], '2-Butenal': [(1.0, 'CH3CHO')],
              'HC8': [(1.0, 'BIGALK')]},
    'SAPRC07TC': {'CSL': [(1.0, 'CRES')], 'MVK': [(1.0, 'MVK')], 'MCR': [(1.0, 'MACR')], '2-Butenal': [(1.0, 'RCHO')],
                  'HC8': [(1.0, 'ALK5')]},
    'MCM331': {},
}
EXTRA_MAP['CRACMM3'] = EXTRA_MAP['CRACMM2']
EXTRA_MAP['SAPRC07TIC'] = EXTRA_MAP['SAPRC07TC']
# MCM331: emitted catechols / cresol go to the explicit MCM species (Decker's phenolic chemistry is MCM-based) instead
# of the baseline CSL lump the MCM deck otherwise keeps; the rest of CSL (guaiacols, ...) stays in CSL.
MCM_PHENOLICS = {'catechol (Decker et al. 2021)': 'CATECHOL', 'methylcatechol (Decker et al. 2021)': 'MCATECHOL',
                 'Phenol, 2-methyl': 'CRESOL'}


def case_er(er, cfg, first):
    """emission-ratio table for one case: Decker's ponderosa ERs, with the measured phenolics replaced by the first
    transect's plume-centre dX/dCO (ppt/ppb = ppbv/ppmv) when cfg['phenolics_from_obs']"""
    er = er.copy()
    if cfg.get('phenolics_from_obs'):
        dco = first.CO - cfg['bg']['CO']
        for col, comp in OBS_PHENOLICS.items():
            k = er.index[er.compound == comp]
            assert len(k) == 1, comp
            er.loc[k, 'ER'] = first[col] / dco
    return er


def mcm_phenolics(er, dco):
    """{MCM species: initial ppb} and the CSL-lump ppb they replace"""
    out, csl = {}, 0.0
    for comp, sp in MCM_PHENOLICS.items():
        r = er[er.compound == comp].iloc[0]
        assert r.route == 'lump' and r.target == 'CSL', comp
        out[sp] = r.ER * dco / 1000.0
        csl += r.ER * r.nC / PER.nm.LUMPS['CSL'] * dco / 1000.0
    return out, csl


def obs_matched(case, cfg, ages):
    """Observation-matched variant of a Decker case: same k_dil, but the initial excess (over Decker's background) of
    every species scaled by f so that bg + f*dCO0*exp(-k_dil*age) is the least-squares fit (in log space) to the archived
    plume-centre CO of all the case's transects at Decker's ages (transect time - SI Table S2 emission time)."""
    t = ages[ages.case == cfg['obs']]
    bg, k = cfg['bg']['CO'], cfg['kdil']
    A = float(np.exp(np.mean(np.log(t.CO - bg) + k * t.age_decker_s)))
    f = A / (cfg['init']['CO'] - bg)
    new = dict(cfg)
    new['init'] = {n: cfg['bg'][n] + f * (v - cfg['bg'][n]) for n, v in cfg['init'].items()}
    new['scale'] = f
    new['note'] = ('observation-matched variant: every initial excess over background x %.3f (fit of the archived FIREX-AQ '
                   'plume-centre CO at k_dil = %.3g s-1; Decker dCO0 %.0f -> %.0f ppb)' % (f, k, cfg['init']['CO'] - bg, A))
    return new


def hours(hms):
    h, m, s = (int(x) for x in hms.split(':'))
    return h + m / 60.0 + s / 3600.0


def plume_conditions(obs, case):
    """median plume-centre T (K), P (hPa), RH (0-1), altitude (m) of the case's transects, and the first transect"""
    o = obs[obs.case == case].sort_values('age_s')
    met = dict(T=float(o.T_C.median()) + 273.15, P=float(o.P_hPa.median()), RH=min(float(o.RH_pct.median()) / 100.0, 0.99),
               alt_m=float(o.alt_m.median()))
    return met, o.iloc[0]


def lognormal_from_moments(N, S, V):
    """total number (cm-3), surface (um2 cm-3), volume (um3 cm-3) -> (Dg um, sigma_g)"""
    a, b = S / (math.pi * N), 6.0 * V / (math.pi * N)
    s2 = (2.0 * math.log(b) - 3.0 * math.log(a)) / 3.0
    s2 = min(max(s2, math.log(1.3) ** 2), math.log(2.2) ** 2)
    return math.exp((math.log(a) - 2.0 * s2) / 2.0), math.exp(math.sqrt(s2))


def smoke_mode(first, met, dco0, co_bg):
    """first-transect size distribution scaled back to emission by the CO dilution ratio (number lower bound:
    coagulation before the first transect is not undone; volume and mass are consistent with dCO)"""
    Dg, sg = lognormal_from_moments(first.N_stp, first.S_stp, first.V_stp)
    amb = (first.P_hPa / P_STP) * (T_STP / (first.T_C + 273.15))
    scale = dco0 / max(first.CO - co_bg, 1.0)
    return dict(Nt=first.N_stp * amb * scale, Dg=Dg, sigma=sg, scale=scale, first_age_s=float(first.age_s))


# ------------------------------------------------------------------------------------- photolysis
def tuv_table(site, date, zout_km, out, workdir):
    tuv = os.environ.get('TUV_DIR')
    if not tuv:
        raise SystemExit('set TUV_DIR to the TUV 5.4 directory (e.g. a clone of github.com/NCAR/TUV, V5.4/)')
    cmd = [sys.executable, os.path.join(ROOT, 'PhotoRatesTUV', 'make_photorates.py'), '--tuv', tuv, '--lat', str(site['lat']),
           '--lon', str(site['lon']), '--date', date, '--alt', str(site['ground_km']), '--zout', '%.2f' % zout_km,
           '--workdir', workdir, '-o', out]
    subprocess.run(cmd, check=True, stdout=subprocess.DEVNULL)
    return cmd


def scale_photo(path, factor, note):
    L = W.rd(path)
    out = []
    for l in L:
        if W.ROW_DATA.match(l) and len(l.split()) >= 10:
            v = [float(x) for x in l.split()]
            out.append('%10.4f %10.3f ' % (v[0], v[1]) + ' '.join('%10.3e' % (x * factor) for x in v[2:]))
        else:
            out.append(l)
    k = next(i for i, l in enumerate(out) if l.startswith('!! Site:'))
    out[k:k] = ['!! ' + note]
    W.wr(path, out)


def sunrise_minutes(path, start_h):
    """minutes from start_h until the solar zenith angle first drops below 90 deg (next UT day, table is periodic)"""
    rows = W.photo_rows(path)
    t = np.array([r[0] for r in rows] + [r[0] + 24 for r in rows])
    sza = np.array([r[1] for r in rows] * 2)
    dark = False
    for ti, z in zip(t, sza):
        if ti < start_h:
            continue
        if z >= 90:
            dark = True
        elif dark:
            return int(round((ti - start_h) * 60 / 10.0) * 10)
    raise ValueError('no sunrise found')


# ------------------------------------------------------------------------------------- baseline deck
def baseline_values(case, cfg, er_deck, er_inorg):
    """{species: (init, bg)} for the baseline deck (only species that change from the template's background)"""
    tv = W.base_values(os.path.join(DECKS, TEMPLATE, 'GasPhaseChems.in'))   # name -> (mw, init, bg)
    dco = cfg['init']['CO'] - cfg['bg']['CO']
    vals = OrderedDict()
    for n, (mw, ini, bg) in tv.items():
        if n in W.KEEP_TEMPLATE:
            continue
        vals[n] = (bg, bg)                                     # no fire emission unless set below
    for n, er in er_deck.items():                              # BBVOCs, Decker Eq. (1); background zero
        vals[n] = (er * dco / 1000.0, 0.0)
    for n in ('CH4', 'CO2'):                                   # long-lived: template background + emission
        vals[n] = (tv[n][2] + er_inorg[n] * dco / 1000.0, tv[n][2])
    for formula, n in (('NH3', 'NH3'), ('SO2', 'SO2'), ('HCl', 'HCl')):
        vals[n] = (tv[n][2] + er_inorg[formula] * dco / 1000.0, tv[n][2])
    for n in ('CO', 'NO', 'NO2', 'HONO', 'O3'):                # Decker SI Tables S3 and S5
        vals[n] = (cfg['init'][n], cfg['bg'][n])
    return vals


def write_main_deck(path, met, start_h, run_min, mix):
    L = W.rd(path)
    sub = [(r'!!\s*Temperature', '%.1f' % met['T']), (r'!!\s*Pressure', '%.1f' % met['P']),
           (r'!!\s*Initial Relative Humidity', '%.3f' % met['RH']), (r'!!\s*Background Relative Humidity', '%.3f' % met['RH']),
           (r'!!\s*Starting Time for Photolysis', '%.4f' % start_h), (r'!!\s*Run Length', '%d' % run_min),
           (r'!!\s*Inversion height', '%.1f' % NO_DEPOSITION_KM), (r'!!\s*Mixing parameter', '%.1f' % mix)]
    for pat, v in sub:
        i = next(k for k, l in enumerate(L) if re.search(pat, l) and not l.strip().startswith('!'))
        L[i] = re.sub(r'^\s*\S+', v, L[i], count=1)
        if pat.endswith('Mixing parameter'):
            L[i] = L[i].split('!!')[0] + ('!! Mixing parameter for Lagrangian parcel (yo^2/4/Ky, s); negative: constant first-order '
                                          'dilution, T_mix = |value| = 1/k_dil')
        if pat.endswith('Inversion height'):
            L[i] = L[i].split('!!')[0] + '!! Inversion height in km (for deposition calcs); 1000 km = no deposition (plume aloft)'
    W.wr(path, L)


def build_case(case, cfg, obs, er, er_inorg, workdir, notes):
    name = 'Decker_%s' % case
    dst = os.path.join(DECKS, name)
    if os.path.exists(dst):
        shutil.rmtree(dst)
    shutil.copytree(os.path.join(DECKS, TEMPLATE), dst)
    for f in ('lumped_initial_conditions.csv', 'species_mapping_proposed.csv'):
        if os.path.exists(os.path.join(dst, f)):
            os.remove(os.path.join(dst, f))
    met, first = plume_conditions(obs, cfg['obs'])
    er = case_er(er, cfg, first)
    er_deck = PER.to_deck_species(er)
    site = SITES[cfg['site']]
    start_h = hours(cfg['start'])
    # photolysis
    zout = max(met['alt_m'] / 1000.0 - site['ground_km'], 0.0)
    pr = os.path.join(dst, 'PhotoRates.in')
    tuv_table(site, cfg['date'], zout, pr, workdir)
    run_min = sunrise_minutes(pr, start_h) if cfg['run_min'] == 'sunrise' else cfg['run_min']
    scale_photo(pr, cfg['j_factor'], 'Decker et al. (2021) %s: every J-value x %.2f (plume-centre attenuation%s)' % (
        case, cfg['j_factor'], '; photolysis off' if cfg['j_factor'] == 0 else ''))
    # gas
    vals = baseline_values(case, cfg, er_deck, er_inorg)
    p = os.path.join(dst, 'GasPhaseChems.in')
    L = W.rd(p)
    rows = W.gas_rows(L)
    for n, (ini, bg) in vals.items():
        W.set_gas(L, rows, n, ini, bg)
    L = [re.sub(r'^2; *[0-9.]+!', '2; %d!' % round(cfg['init']['CO']), l) for l in L]
    L[0] = '!! GasPhaseChems.in - Decker et al. (2021) %s plume (FIREX-AQ 2019); built by PublishedPlumesTranslation/build_plume_decks.py' % case
    for i, l in enumerate(L):
        if l.startswith('!! NOTE: Values below are for'):
            L[i] = ('!! NOTE: Values below are for the Decker et al. (2021) %s plume: CO, NO, NO2, HONO, O3 from their SI Tables S3/S5; '
                    'BBVOCs = ponderosa pine emission ratios (ponderosa_er.csv) x initial excess CO (%.0f ppb), zero background' % (
                        case, cfg['init']['CO'] - cfg['bg']['CO']))
    if cfg.get('note'):
        k = next(i for i, l in enumerate(L) if l.startswith('!! NOTE: Values below are for'))
        L[k + 1:k + 1] = ['!! NOTE: ' + cfg['note']]
    W.wr(p, L)
    # aerosol: FIREX-AQ smoke composition, size distribution from the first transect
    sm = smoke_mode(first, met, cfg['init']['CO'] - cfg['bg']['CO'], cfg['bg']['CO'])
    comp = list(W.first_mode_species(os.path.join(DECKS, SMOKE_COMPOSITION, 'AerosolModes.in')).items())
    W.replace_first_mode(os.path.join(dst, 'AerosolModes.in'), '%d ; %.4f ; %.3f;' % (round(sm['Nt']), sm['Dg'], sm['sigma']),
                         'Decker %s smoke (FIREX-AQ first transect, scaled to emission)' % case, comp)
    shutil.copy(os.path.join(DECKS, SMOKE_COMPOSITION, 'EnvAerosolModes.in'), os.path.join(dst, 'EnvAerosolModes.in'))
    # main deck
    write_main_deck(os.path.join(dst, 'ASPInputDeck.in'), met, start_h, run_min, -1.0 / cfg['kdil'])
    if cfg.get('phenolics_from_obs'):
        k = next(i for i, l in enumerate(L) if l.startswith('!! NOTE: Values below are for'))
        L[k + 1:k + 1] = ['!! NOTE: phenol, catechol and cresol initialised from the first transect\'s plume-centre dX/dCO '
                          '(UW I- CIMS), as Decker et al. (2021) did for Castle: ' +
                          ', '.join('%s %.3g ppb/ppm' % (c.split(' (')[0], er[er.compound == c].ER.iloc[0]) for c in OBS_PHENOLICS.values())]
        W.wr(p, L)
    info = dict(case=case, deck=name, ic_scale=cfg.get('scale', 1.0), phenolics_from_obs=bool(cfg.get('phenolics_from_obs')),
                **{'ER_' + c.split(' (')[0].replace(' ', '').replace(',', ''): er[er.compound == c].ER.iloc[0] for c in OBS_PHENOLICS.values()}, date=cfg['date'], start_utc=cfg['start'], run_min=run_min, T_K=met['T'], P_hPa=met['P'],
                RH=met['RH'], plume_alt_m=met['alt_m'], tuv_zout_km=zout, j_factor=cfg['j_factor'], kdil=cfg['kdil'],
                T_mix_s=1.0 / cfg['kdil'], Nt=sm['Nt'], Dg_um=sm['Dg'], sigma=sm['sigma'], aerosol_scale=sm['scale'],
                first_transect_age_s=sm['first_age_s'], CO0=cfg['init']['CO'], dCO0=cfg['init']['CO'] - cfg['bg']['CO'])
    return dst, met, info, er


# ------------------------------------------------------------------------------------- mechanism decks
def build_mech(case, mech, base_dir, met, notes, er, dco):
    fam = W.FAMILY[mech]
    dst = os.path.join(DECKS, 'Decker_%s_%s' % (case, mech))
    if os.path.exists(dst):
        shutil.rmtree(dst)
    shutil.copytree(os.path.join(DECKS, 'Williams_%s' % mech), dst)
    base = W.base_values(os.path.join(base_dir, 'GasPhaseChems.in'))
    got, mw_of = W.mech_gas(mech, base, met['T'], met['P'])
    for src, terms in EXTRA_MAP[mech].items():
        if src in base:
            for c, sp in terms:
                v = got.setdefault(sp, [0.0, 0.0])
                v[0] += c * base[src][1]
                v[1] += c * base[src][2]
    if mech == 'MCM331':
        ph, csl = mcm_phenolics(er, dco)
        for sp, v in ph.items():
            got.setdefault(sp, [0.0, 0.0])[0] += v
        got['CSL'][0] -= csl
        assert got['CSL'][0] > -1e-9, got['CSL']
    # every emitted baseline species must reach this mechanism (the mapping tables only list the Williams species)
    _, mapping = W.read_map(mech)
    mapped = {src for src, terms in mapping if terms} | set(EXTRA_MAP[mech]) | set(W.KEEP_TEMPLATE)
    lost = [n for n, (mw, ini, bg) in base.items() if ini - bg > 1e-6 and n not in mapped and W.ivoc_k(n) is None]
    if lost:
        raise KeyError('%s: emitted baseline species with no mapping: %s' % (mech, ', '.join(lost)))
    tv = W.template_values(mech)
    need = set(got)
    if fam == 'ae7':      # particle organics of the smoke mode map to AERO7 POA species even when their gas is zero
        sp0 = list(W.first_mode_species(os.path.join(base_dir, 'AerosolModes.in')).items())
        need |= {n for n, v in W.oa_particle(fam, sp0) if n in W.cmaq_ae.BIN_MAP.values()}
    for s in sorted(need):
        if s not in tv:
            if fam == 'ae7' and s in W.cmaq_ae.BIN_MAP.values():
                W.copy_rows(s, 'CB6r5', dst)
                mw_of[s] = W.template_values('CB6r5')[s][0]
                notes.append('%s: %s added from Williams_CB6r5 (AERO7 species; partitioning only)' % (mech, s))
            else:
                raise KeyError('%s: %s not in the Williams_%s deck' % (mech, s, mech))
    p = os.path.join(dst, 'GasPhaseChems.in')
    L = W.rd(p)
    rows = W.gas_rows(L)
    # species of the template that the mapping does not set: no fire emission (initial = background)
    for s, (mw, ini, bg) in W.template_values(mech).items():
        if s not in got and s not in W.KEEP_TEMPLATE and s in rows:
            W.set_gas(L, rows, s, bg, bg)
    for s, (ini, bg) in got.items():
        W.set_gas(L, rows, s, ini, bg)
    co = base['CO'][1]
    L = [re.sub(r'^2; *[0-9.]+!', '2; %d!' % round(co), l) for l in L]
    for i, l in enumerate(L):
        if l.startswith('!! NOTE: Values below are for'):
            L[i] = '!! NOTE: Values below are for the Decker et al. (2021) %s plume, mapped from Decker_%s/; see PublishedPlumesTranslation/' % (case, case)
    W.wr(p, L)
    # aerosol: the case's smoke mode with organics mapped by the mechanism's rules (dropped if no particle phase)
    hdr_lines = [l for l in W.rd(os.path.join(base_dir, 'AerosolModes.in')) if W.MODE_RE.match(l.strip()) and not l.strip().startswith('!')]
    hdr = hdr_lines[0]
    sp = list(W.first_mode_species(os.path.join(base_dir, 'AerosolModes.in')).items())
    org_names = {l.split(';')[0].strip() for l in W.rd(os.path.join(dst, 'OrgPhaseChems.in'))
                 if l.strip() and not l.strip().startswith('!') and ';' in l}
    part = W.oa_particle(fam, sp)
    keep = [(n, v) for n, v in part if (n in dict(sp) and W.ivoc_k(n) is None) or n in org_names]
    for n, v in part:
        if (n, v) not in keep:
            notes.append('%s: particle %s (mass fraction %.4g) dropped: no particle phase in this deck (C* >= 1e4)' % (mech, n, v))
    W.replace_first_mode(os.path.join(dst, 'AerosolModes.in'), hdr, 'Decker %s smoke (FIREX-AQ first transect, scaled to emission)' % case, keep)
    shutil.copy(os.path.join(base_dir, 'ASPInputDeck.in'), os.path.join(dst, 'ASPInputDeck.in'))
    # photolysis: mechanism columns rebuilt from the case's TUV table (same rules as WilliamsFlats_<MECH>)
    tp = os.path.join(DECKS, 'Williams_%s' % mech, 'PhotoRates.in')
    out = os.path.join(dst, 'PhotoRates.in')
    if open(tp).read() == open(os.path.join(DECKS, 'Williams', 'PhotoRates.in')).read():
        shutil.copy(os.path.join(base_dir, 'PhotoRates.in'), out)
    else:
        hdr = [l for l in W.rd(os.path.join(base_dir, 'PhotoRates.in')) if l.startswith('!! Command:') or l.startswith('!! Site:')
               or l.startswith('!!   ') or l.startswith('!! Decker')]
        W.build_photo(tp, os.path.join(DECKS, 'Williams', 'PhotoRates.in'), os.path.join(base_dir, 'PhotoRates.in'), out, hdr)
    for f in ('CMAQ_OA_MAPPING.txt', 'OA_MAPPING_WilliamsFlats.txt'):
        if os.path.exists(os.path.join(dst, f)):
            os.remove(os.path.join(dst, f))
    rows, mapping = W.read_map(mech)
    fn = W.MAPFILE.get(mech, 'SPECIES_MAPPING.csv')
    with open(os.path.join(dst, fn), 'w', newline='') as fh:
        w = csv.writer(fh)
        w.writerow(rows[0])
        for r in rows[1:]:
            if r[0] in base:
                r = list(r)
                r[2], r[3] = '%.6g' % base[r[0]][1], '%.6g' % base[r[0]][2]
            w.writerow(r)
    return dst


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--cases', nargs='+', default=list(DECKER), help='Decker cases (each also gets its <CASE>obs variant)')
    ap.add_argument('--no-obs-variant', action='store_true', help="skip the observation-matched '<CASE>obs' variants")
    ap.add_argument('--no-mech', action='store_true', help='baseline decks only')
    ap.add_argument('--workdir', default=os.path.join(HERE, 'tuv_work'))
    a = ap.parse_args()
    er = pd.read_csv(os.path.join(HERE, 'ponderosa_er.csv'))
    inorg = er[er.route == 'inorganic'].set_index('formula').ER.to_dict()
    obs = pd.read_csv(os.path.join(HERE, 'plume_obs.csv'))
    infos, notes = [], []
    import compare_decker as C          # transect ages (Decker SI Table S2)
    ages = C.obs_ages()
    todo = []
    for case in a.cases:
        todo.append((case, DECKER[case]))
        if not a.no_obs_variant:
            todo.append((case + OBS_SUFFIX, obs_matched(case, DECKER[case], ages)))
    for case, cfg in todo:
        dst, met, info, er_case = build_case(case, cfg, obs, er, inorg, a.workdir, notes)
        infos.append(info)
        print('%s: written (T %.1f K, P %.0f hPa, RH %.2f, start %s UTC, %d min, k_dil %.2g s-1, J x %.2f, smoke %.3g cm-3 %.3f um %.2f)' % (
            os.path.basename(dst), met['T'], met['P'], met['RH'], cfg['start'], info['run_min'], cfg['kdil'], cfg['j_factor'],
            info['Nt'], info['Dg_um'], info['sigma']))
        if not a.no_mech:
            for m in MECHS:
                build_mech(case, m, dst, met, notes, er_case, cfg['init']['CO'] - cfg['bg']['CO'])
            print('  + %d mechanism decks' % len(MECHS))
    pd.DataFrame(infos).to_csv(os.path.join(HERE, 'case_summary.csv'), index=False, float_format='%.5g')
    for n in sorted(set(notes)):
        print('  note: ' + n)


if __name__ == '__main__':
    main()
