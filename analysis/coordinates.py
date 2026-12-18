"""Astronomical reference frames and velocities. Use the bundled Earth orientation table."""

from .calibration import C as c, HYDROGEN, SIDEREAL, CENTER
import numpy as np
from astropy.coordinates import SkyCoord, EarthLocation, FK4, FK5
from astropy.time import Time
from astropy.utils import iers
from astropy import units as u

iers.conf.auto_download = False
iers.conf.auto_max_age = None
iers.earth_orientation_table.set(iers.IERS_B.open(iers.IERS_B_FILE))

p = dict(
    ra_deg=[291.35833333333335, 292.075],
    dec_deg=-26.95,
    ra_error_s=5,
    dec_error_arcmin=20,
    calibration_time="1977-08-16T03:16:01",
    sidereal_per_solar=SIDEREAL,
    f_ref_MHz=1420.4056,
    f_2LOcenter_MHz=120.1,
)
ref = HYDROGEN / 1e6
oh = EarthLocation.from_geodetic(-83.0498, 40.2506, 280 * u.m)
gbt = EarthLocation.from_geocentric(882589.638, -4924872.319, 3943729.355, unit=u.m)
original = Time(p["calibration_time"], scale="utc")
star = SkyCoord("19h28m19.82s -26d40m12.3s")
apex = SkyCoord(270 * u.deg, 30 * u.deg, frame=FK4(equinox=Time("B1900"))).icrs


def solar(sc):
    return 20 * np.cos(sc.separation(apex).to_value(u.rad))


def corr(sc, tm, loc=oh, frame="barycentric"):
    return sc.radial_velocity_correction(kind=frame, obstime=tm, location=loc).to_value(
        u.km / u.s
    )


def rvel(f):
    return c * (1 - f / ref)


def vlsr(f, cr):
    return rvel(f / (1 + cr / c))


def point(ra, dec=p["dec_deg"]):
    return SkyCoord(ra=np.asarray(ra) * u.deg, dec=np.asarray(dec) * u.deg)


def track(t, dec_step):
    """Offsets in arcminutes. The six point fit sets the clock origin."""
    anchor = point(p["ra_deg"]).transform_to(FK5(equinox=original))
    shift = (t - CENTER) * SIDEREAL / 240
    sc = FK5(
        ra=(anchor.ra.deg[:, None] + shift) * u.deg,
        dec=(anchor.dec.deg[:, None] + np.zeros_like(t) + dec_step / 60) * u.deg,
        equinox=original,
    ).transform_to(point(0).frame)
    sc = point(sc.ra.deg, sc.dec.deg)
    velocity = corr(sc, original + (t - 80170) * u.s) + solar(sc)
    return sc.ra.deg, sc.dec.deg, velocity


def main():
    """Check the independent velocity corrections for both observatories."""
    from .tables import read, write, ORIGINAL, DATA
    from .event import gap

    records = []
    for name, sc in zip(
        ("positive", "negative", "target"), [point(a) for a in p["ra_deg"]] + [star]
    ):
        heliocentric = corr(sc, original, frame="heliocentric")
        bc = corr(sc, original)
        solar_term = solar(sc)
        speed = corr(sc, original + np.array([-gap, 0.0, gap]) * u.s)
        for f in (1419.9856, 1420.3556, 1420.4556, 1420.7256, 1420.726, 1420.9256):
            records.append(
                dict(
                    direction=name,
                    receiver_MHz=f,
                    receiver_kms=rvel(f),
                    helio_kms=vlsr(f, heliocentric),
                    bary_kms=vlsr(f, bc),
                    lsr_kms=vlsr(f, bc + solar_term),
                    earth_Hz_s=f * 1e6 * (speed[2] - speed[0]) / (2 * gap * c),
                )
            )
    write("velocities", records)
    tracks = read("gbt_track", DATA)
    observations = [q for q in read("green_bank", ORIGINAL) if q["product"] == "medium"]
    assert len(observations) == len(tracks) == 12
    targets = []
    for row, h in zip(tracks, observations):
        assert row["scan"] == h["scan"]
        duration = 279 * float(h["tsamp"])
        times = (
            Time(float(h["tstart"]), format="mjd")
            + np.array([0.0, 0.5, 1.0]) * duration * u.s
        )
        assert row["start_utc"] == times[0].isot
        direction = point(15 * float(h["src_raj"]), float(h["src_dej"]))
        b2 = corr(star, times, gbt)
        nu = 1420.726 * (1 + b2 / c) / (1 + corr(star, original) / c)
        values = dict(
            beam_arcmin=12.60 / (nu[1] / 1e3),
            predicted_MHz=nu[1],
            drift_Hzs=(nu[2] - nu[0]) * 1e6 / duration,
            pointing_LSR_corr=corr(direction, times[1], gbt) + solar(direction),
        )
        for k, value in values.items():
            assert abs(float(row[k]) - value) < 1e-8, (row["scan"], k, value, row[k])
        targets.append(dict(scan=row["scan"], start_utc=row["start_utc"], **values))
    write("gbt_track", targets)
