"""Load an NSRDB TMY CSV (as written by PySAM FetchResourceFiles) and add solar position.

Solar position: NREL SPA via pvlib (Reda & Andreas 2004; Holmgren et al. 2018).
NSRDB TMY timestamps are local standard time at HH:30, i.e. hourly averages
centred on the half hour, so the sun position is evaluated at HH:30.
"""
import numpy as np
import pandas as pd
import pvlib


def load_nsrdb_tmy(path):
    meta = pd.read_csv(path, nrows=1)
    lat = float(meta["Latitude"].iloc[0])
    lon = float(meta["Longitude"].iloc[0])
    tz = float(meta["Time Zone"].iloc[0])
    elev = float(meta["Elevation"].iloc[0])
    df = pd.read_csv(path, skiprows=2)
    df = df[["Year", "Month", "Day", "Hour", "Minute", "DNI", "GHI", "DHI",
             "Temperature", "Wind Speed", "Wind Direction", "Pressure"]].copy()
    assert len(df) == 8760, f"expected 8760 hourly rows, got {len(df)}"
    # dummy non-leap year so the 8760 h form one continuous series (matches the load file)
    idx = pd.to_datetime(dict(year=2023, month=df.Month, day=df.Day,
                              hour=df.Hour, minute=df.Minute))
    tzname = f"Etc/GMT{int(-tz):+d}"  # Etc/GMT+8 == UTC-8 (POSIX sign convention)
    idx_tz = idx.dt.tz_localize(tzname)
    sp = pvlib.solarposition.get_solarposition(pd.DatetimeIndex(idx_tz), lat, lon,
                                               altitude=elev,
                                               pressure=df["Pressure"].values * 100,
                                               temperature=df["Temperature"].values)
    df["zenith"] = sp["apparent_zenith"].values
    df["azimuth_N"] = sp["azimuth"].values          # deg clockwise from north
    df.index = pd.DatetimeIndex(idx.dt.floor("h"))  # align with load file (HH:00 labels)
    return df, dict(lat=lat, lon=lon, tz=tz, elev=elev)
