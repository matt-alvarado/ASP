"""Ponderosa pine BBVOC emission ratios (ppbv per ppmv CO) as used by Decker et al. (2019, 2021):
the average of the FLAME-4 (Hatch et al. 2015/2017, Stockwell et al. 2015) and FIREX-lab
(Koss et al. 2018, Selimovic et al. 2018) ponderosa pine burns, taken from NEIVAv1.0
(Shahid et al., GMD 17, 7679, 2024), and each compound routed to the ASP baseline deck species with
NEIVATranslation/neiva_map.py (explicit species, carbon-conserving lumps, or IVOC bins by C*).

    NEIVA_DIR=/path/to/NEIVAv1.0 python3 ponderosa_er.py      writes ponderosa_er.csv and prints a summary

ER_x = (EF_x / M_x) / (EF_CO / M_CO) * 1000, with each campaign's own CO EF.  A compound measured in both
campaigns gets the mean of the two campaign ERs; otherwise the one available.  Within a campaign, the
first study column that has the compound is used (FLAME-4: hatch17, hatch15, stockwell15;
FIREX lab: koss18, selimovic18), as these papers report the same burns.
"""
import os, sys
import numpy as np, pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'NEIVATranslation'))
import neiva_data as nd, neiva_map as nm

CAMPAIGNS = {'FLAME4': ['EF_ponderosa_pine_hatch17', 'EF_ponderosa_pine_hatch15', 'EF_ponderosa_pine_stockwell15'],
             'FIREXlab': ['EF_ponderosa_pine_koss18', 'EF_ponderosa_pine_selimovic18']}
M_CO = 28.01


def campaign_er(ef, cols):
    vals = ef[cols].apply(pd.to_numeric, errors='coerce').where(lambda v: v > 0)
    co = ef.index[ef.formula == 'CO'][0]
    er = pd.Series(np.nan, index=ef.index)
    for c in cols:                                   # first column with data wins
        e = vals[c] / ef.mm / (vals.at[co, c] / M_CO) * 1000.0
        er = er.fillna(e)
    return er


GROUP = r'\+|, other|isomer|fragment|fregment'
# Decker et al. (2021) SI: C7H8O2 assigned to methylcatechol, ER 0.4 ppbv/ppmv CO = 1/3 of the catechol ER
DECKER_EXTRA = [('C6H6O2', 'catechol (Decker et al. 2021)', 110.11, 1.2), ('C7H8O2', 'methylcatechol (Decker et al. 2021)', 124.14, 0.4)]


EXPLICIT_EXTRA = {'methyl vinyl ketone': 'MVK', 'methacrolein': 'MCR', 'crotonaldehyde': '2-Butenal', 'hcn': 'HCN'}


def dedupe(ef):
    """Isomer sums (mostly FIREX-lab PTR ions) and PTR fragments double-count compounds that the other
    measurements report individually: a group row is dropped when any individual compound of the same
    formula is in the table.  Group rows without individual members are kept (routed by C*, usually IVOC9).
    The C6H6O2 sum (5-methylfurfural + catechol + resorcinol) is replaced by Decker's catechol value."""
    grp = ef.compound.str.contains(GROUP, case=False, regex=True)
    indiv_formulas = set(ef.loc[~grp, 'formula'])
    drop = grp & (ef.formula.isin(indiv_formulas) | ef.compound.str.contains('fragment|fregment', case=False)) | (ef.formula == 'C6H6O2') & grp
    return ef[~drop].copy(), ef[drop].copy()


def build():
    ef = nd.load_integrated()
    ef = ef[ef.pollutant_category.isin(['NMOC_g', 'inorganic gas', 'methane'])].copy()
    for k, cols in CAMPAIGNS.items():
        ef['ER_' + k] = campaign_er(ef, cols)
    ef['ER'] = ef[['ER_FLAME4', 'ER_FIREXlab']].mean(axis=1)
    ef = ef[ef.ER > 0]
    ef, dropped = dedupe(ef)
    build.dropped = dropped
    extra = pd.DataFrame([dict(id='decker2021:' + c.split()[0], formula=f, compound=c, mm=m, ER=v, pollutant_category='NMOC_g')
                          for f, c, m, v in DECKER_EXTRA])
    ef = pd.concat([ef, extra], ignore_index=True)
    prop = nd.load_property().drop_duplicates('id').set_index('id')
    rows = []
    for _, r in ef.iterrows():
        if r.pollutant_category != 'NMOC_g' and str(r.compound).strip().lower() not in EXPLICIT_EXTRA:
            rows.append(dict(route='inorganic', target=r.formula, nC=None))
            continue
        if str(r['id']).startswith('decker2021'):      # catechols -> the baseline cresol lump, as the other phenolics
            rows.append(dict(route='lump', target='CSL', nC=nm.ncarbon(r.formula)))
            continue
        p = prop.loc[r['id']] if r['id'] in prop.index else None
        g = lambda a: (getattr(p, a) if p is not None and getattr(p, a) == getattr(p, a) else None)
        key = str(r.compound).strip().lower()
        if key in EXPLICIT_EXTRA:                     # baseline species that neiva_map.py lumps or skips
            rows.append(dict(route='explicit', target=EXPLICIT_EXTRA[key], nC=nm.ncarbon(r.formula), cstar=g('cstar'), kOH=g('kOH')))
            continue
        route, tgt, nC = nm.classify(r.formula, r.compound, g('voc_type') or '', g('smile') or '', g('kOH'), g('cstar'))
        if route == 'ivoc':
            tgt = nm.ivoc_bin(g('cstar'))
        rows.append(dict(route=route, target=tgt, nC=nC, cstar=g('cstar'), kOH=g('kOH')))
    out = pd.concat([ef[['id', 'formula', 'compound', 'mm', 'ER_FLAME4', 'ER_FIREXlab', 'ER']].reset_index(drop=True),
                     pd.DataFrame(rows)], axis=1)
    return out


def to_deck_species(er):
    """{baseline species: ppbv per ppmv CO} (lumps carbon-conserving, IVOC bins mass-conserving)"""
    d = {}
    for _, r in er.iterrows():
        if r.route == 'explicit':
            s, f = r.target, 1.0
        elif r.route == 'lump':
            s, f = r.target, r.nC / nm.LUMPS[r.target]
        elif r.route == 'ivoc':
            s, f = 'IVOC%d' % int(r.target), r.mm / nm.IVOC_MW[int(r.target)]
        else:
            continue
        d[s] = d.get(s, 0.0) + r.ER * f
    return d


if __name__ == '__main__':
    er = build()
    er.to_csv(os.path.join(HERE, 'ponderosa_er.csv'), index=False, float_format='%.6g')
    print('compounds: %d (FLAME-4 %d, FIREX lab %d, both %d)' % (len(er), er.ER_FLAME4.notna().sum(), er.ER_FIREXlab.notna().sum(),
                                                                  (er.ER_FLAME4.notna() & er.ER_FIREXlab.notna()).sum()))
    d = build.dropped
    print('dropped %d isomer-sum/fragment rows (ER %.1f): %s' % (len(d), d.ER.sum(), '; '.join(d.sort_values('ER', ascending=False).compound.head(8))))
    print(er.groupby('route').ER.agg(['size', 'sum']).round(2).to_string())
    for k, v in sorted(to_deck_species(er).items(), key=lambda kv: -kv[1]):
        print('  %-14s %8.3f ppbv/ppmv CO' % (k, v))
