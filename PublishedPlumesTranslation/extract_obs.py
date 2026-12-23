"""Plume-centre observations of the four Decker et al. (2021) FIREX-AQ plumes -> plume_obs.csv

    python3 extract_obs.py <data_dir>

<data_dir> holds the NASA ASDC FIREX-AQ files (Earthdata login needed to download):
  DC-8 1-s merge          FIREXAQ-mrg01-DC8_merge_20190807_R4.ict          (Williams Flats, WF1 and WF2)
  NOAA-CHEM Twin Otter    FIREXAQ-{FLIGHTDATA,NONO2O3,COCO2CH4,UWCIMS,JNO2,FSU-SMOKEAGE,UHSAS}_N48_2019082{1,8}_R*.ict
                                                                               (Castle 21 Aug, Cow 28 Aug local date)
Transects: contiguous in-smoke records of the fire (gaps > 30 s split them); plume centre = mean of the records with
CO in the top 5 % of the transect ("top 5 %" method of Peng et al. 2020, as in Decker et al. 2021).  Times are seconds
after 00 UTC of the file date (values > 86400 are the next UTC day).  Aerosol N, S, V are at STP (273 K, 1013 hPa).
"""
import os, sys, glob
import numpy as np, pandas as pd

# case: (platform, file date, fire id, time window [s after 00 UTC of file date]); windows select the patterns Decker used
CASES = {'WF1': ('DC8', '20190807', 10, (84600, 89500)),       # 23:30-00:51 UTC, ~3.9-4.5 km
         'WF2': ('DC8', '20190807', 10, (90600, 94900)),       # 01:10-02:21 UTC, 5.15 km
         'Castle': ('N48', '20190821', 6, (90000, 91400)),     # 01:00-01:25 UTC, transects 1-4 (before the Ikes smoke)
         'Cow': ('N48', '20190828', 8, (98400, 100800))}       # 03:20-04:00 UTC, the after-sunset pattern
DC8_COLS = {'Time_Start': 't', 'Latitude': 'lat', 'Longitude': 'lon', 'MSL_GPS_Altitude': 'alt_m', 'Static_Air_Temp': 'T_C',
            'Static_Pressure': 'P_hPa', 'Relative_Humidity': 'RH_pct', 'fire_id': 'fire', 'Smoke_flag': 'smoke', 'transect_smoke_age': 'age_s',
            'CO_LGR': 'CO', 'CO_DACOM': 'CO_b', 'O3_CL': 'O3', 'NO_CL': 'NO', 'NO2_CL': 'NO2', 'HNO2_NOAACIMS': 'HONO_ppt', 'NOy_CL': 'NOy',
            'PAN_GTCIMS': 'PAN_ppt', 'nSMPS_stdPT': 'N_stp', 'sSMPS_stdPT': 'S_stp', 'vSMPS_stdPT': 'V_stp', 'jNO2_NO_O3P_CAFS': 'jNO2'}
N48_COLS = {'GPSLat': 'lat', 'GPSLon': 'lon', 'GPSAlt': 'alt_m', 'AmbTemp': 'T_C', 'StaticPrs': 'P_hPa', 'RelHumidity': 'RH_pct',
            'Fire_ID': 'fire', 'age': 'age_s', 'Transect_Plume_Number': 'transect', 'O3_ppbv': 'O3', 'HNO2_UWCIMS': 'HONO_ppt',
            'nfine_UHSAS1': 'N_stp', 'sfine_UHSAS1': 'S_stp', 'vfine_UHSAS1': 'V_stp', 'jNO2_total': 'jNO2',
            'C6H6O_UWCIMS': 'phenol_ppt', 'C6H6O2_UWCIMS': 'catechol_ppt', 'C7H8O_UWCIMS': 'cresol_ppt', 'N2O5_UWCIMS': 'N2O5_ppt'}


def ict(path, encoding='latin-1'):
    n = int(open(path, encoding=encoding).readline().split(',')[0])
    df = pd.read_csv(path, skiprows=n - 1, skipinitialspace=True, encoding=encoding, low_memory=False)
    df.columns = [c.strip() for c in df.columns]
    num = df.select_dtypes('number')
    df[num.columns] = num.mask(num <= -999)
    return df


def dc8(d, date):
    df = ict(os.path.join(d, 'FIREXAQ-mrg01-DC8_merge_%s_R4.ict' % date))
    df = df[[c for c in DC8_COLS if c in df]].rename(columns=DC8_COLS)
    df['CO'] = df.CO.fillna(df.CO_b)
    return df


def n48(d, date):
    parts = []
    for f in sorted(glob.glob(os.path.join(d, 'FIREXAQ-*_N48_%s_*.ict' % date))):
        x = ict(f)
        x = x.drop(columns=[c for c in ('Time_Stop', 'Time_Mid') if c in x])
        x['t'] = x.Time_Start.round().astype(int)
        parts.append(x.drop(columns='Time_Start').groupby('t').mean(numeric_only=True))
    df = pd.concat(parts, axis=1).sort_index().reset_index()
    df['CO'] = df.CO_ppmv * 1000.0
    df['NO'] = df.NO_pptv / 1000.0
    df['NO2'] = df.NO2_pptv / 1000.0
    df = df.rename(columns=N48_COLS)
    df['smoke'] = df.fire.notna().astype(float)
    return df


def transects(df, fire, win):
    s = df[(df.fire == fire) & (df.t >= win[0]) & (df.t <= win[1])].copy()
    s['seg'] = (s.t.diff() > 30).cumsum()
    rows = []
    for k, g in s.groupby('seg'):
        if len(g) < 10 or g.CO.notna().sum() < 10:
            continue
        top = g[g.CO >= g.CO.quantile(0.95)]
        r = top.mean(numeric_only=True)
        r['n_records'] = len(g)
        rows.append(r)
    return pd.DataFrame(rows)


def main(d):
    out = []
    cache = {}
    for case, (plat, date, fire, win) in CASES.items():
        key = (plat, date)
        if key not in cache:
            cache[key] = dc8(d, date) if plat == 'DC8' else n48(d, date)
        t = transects(cache[key], fire, win)
        t.insert(0, 'case', case)
        t.insert(1, 'platform', plat)
        t.insert(2, 'file_date', date)
        t['HONO'] = t.HONO_ppt / 1000.0
        out.append(t)
    keep = ['case', 'platform', 'file_date', 't', 'n_records', 'lat', 'lon', 'alt_m', 'T_C', 'P_hPa', 'RH_pct', 'age_s', 'CO', 'O3', 'NO', 'NO2',
            'HONO', 'NOy', 'PAN_ppt', 'phenol_ppt', 'catechol_ppt', 'cresol_ppt', 'N2O5_ppt', 'jNO2', 'N_stp', 'S_stp', 'V_stp']
    res = pd.concat(out, ignore_index=True)
    res = res[[c for c in keep if c in res]]
    res.to_csv(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'plume_obs.csv'), index=False, float_format='%.5g')
    pd.set_option('display.width', 250)
    print(res[['case', 't', 'alt_m', 'T_C', 'P_hPa', 'RH_pct', 'age_s', 'CO', 'O3', 'NO', 'NO2', 'HONO', 'jNO2', 'N_stp', 'S_stp', 'V_stp']].round(3).to_string())


if __name__ == '__main__':
    main(sys.argv[1])
