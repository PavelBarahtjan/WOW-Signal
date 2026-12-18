"""Checks on the observations, published tables and extra sensitivity calculations."""

import math
from statistics import mean
import numpy as np
from .tables import ROOT, OUT, DATA, ORIGINAL, read, write


def where(rows, **which):
    return [q for q in rows if all(q[k] == str(v) for k, v in which.items())]


def one(rows, **which):
    items = where(rows, **which)
    if len(items) != 1:
        raise ValueError(f"Expected one match, got {len(items)} for {which}")
    return items[0]


def summary():
    rows = []

    def save(test, measure, value, unit):
        rows.append(dict(test=test, measure=measure, value=value, unit=unit))

    event = read("event", ORIGINAL)
    assert len(event) == 82 and all(len(r["channels_1_to_50"]) == 50 for r in event)
    assert "".join(q["channels_1_to_50"][1] for q in event[57:63]) == "6EQUJ5"
    assert event[60]["LO2_MHz"] == "120.185"
    assert [r["channels_1_to_50"][1] for r in event[63:69]] == list(".11..1")
    save("printout", "cells", len(event) * 50, "cells")
    fit = one(read("pulse_models"), order=-1, model="finite")
    for k in ("beam_fwhm_s", "crossing_s"):
        save("six_readings", k, float(fit[k]), "s")
    ranks = read("frequency_ranks")
    for survey in ("HI4PI", "LAB"):
        for field in ("plane", "near"):
            for mode in ("slow", "fast", "direct"):
                q = where(ranks, survey=survey, field=field, metric="r", mode=mode)
                assert (len(q), sum(int(t["rows"]) for t in q)) == (
                    (12, 4254) if field == "plane" else (11, 1053)
                )
                test = "_".join([survey, field, mode])
                save(test, "dates", len(q), "dates")
                save(test, "lower_first", sum(t["rank_low"] == "1" for t in q), "dates")
                for k in ("low", "published"):
                    save(test, k, mean(float(t[k]) for t in q), "mean_r")
        for field in ("outside", "flanks", "separate"):
            q = one(ranks, survey=survey, field=field, metric="r", mode="slow", day=15)
            test = "_".join([survey, field, "15"])
            for k in ("low", "published"):
                save(test, k, float(q[k]), "r")
            for k in ("rank_low", "rank_pub"):
                save(test, k, int(q[k]), "rank_of_12")
        other = [
            q
            for q in where(
                ranks, survey=survey, field="flanks", mode="slow", metric="r"
            )
            if q["day"] != "15"
        ]
        assert len(other) == 8
        save(
            survey + "_other_flanks",
            "lower_above_published",
            sum(float(q["low"]) > float(q["published"]) for q in other),
            "dates_of_8",
        )
    for row in where(read("season_best"), mode="ten"):
        test = row["month"] + "_" + row["pointing"]
        for k in ("a", "b", "reference_kHz", "r"):
            save(
                test,
                k,
                float(row[k]),
                {"a": "sign", "b": "sign", "reference_kHz": "kHz", "r": "r"}[k],
            )
    for q in where(
        read("motion_pooled"),
        field="plane",
        measure="cap3",
        channels="all",
        taper=1,
        average="date pair",
    ):
        save(
            "motion_lag_" + q["lag"],
            "lower_above_published",
            int(q["low_beats_published"]),
            "pairs_of_11",
        )
    for rule in ("listing6", "partial50", "freeze6"):
        r = one(read("responses"), rule=rule, order=1, kind="finite")
        for k in ("first_after", "after_max"):
            save(rule, k, float(r[k]), "noise_units")
    for r in where(read("passband"), criterion="accept"):
        name = r["kind"] + ("_earlier" if r["order"] == "-1" else "_later")
        save(name, "minimum_other_pass", float(r["minimum"]), "noise_units")
        save(name, "retained", int(r["accepted"]), "fits_of_36360")
    for r in read("drift"):
        save("drift_order_" + r["order"], "example", float(r["example_Hz_s"]), "Hz/s")
    q = where(read("return_timing"), day=13, model="independent", half_s=80, dropped=-1)
    ref = next(r for r in q if abs(float(r["FWHM"]) - float(fit["beam_fwhm_s"])) < 1e-4)
    save("13_August", "joint_delay", float(ref["fit_sec"]), "s")
    for r in where(
        read("multi_date_drift"), position="nominal", groups="13,15", pad_kHz=0
    ):
        save(
            "13_and_15_" + r["f0_MHz"],
            "common_frequency_gap",
            float(r["steady_gap_kHz"]),
            "kHz",
        )
    save(
        "fixed_frequency",
        "largest_minimum_six",
        max(
            int(r["six_min_max"]) for r in where(read("fixed_rounding"), okay_for_Wow=1)
        ),
        "printed_code",
    )
    for r in read("star_counts"):
        test = "Gaia_" + r["km_s"]
        save(test, "matches", int(r["matches"]), "stars_of_138")
        save(test, "as_many", int(r["as_many"]), "placements_of_254")
    for r in read("gas_summary"):
        test = "GASS_" + r["target_km_s"] + "_half_" + r["half_range"]
        save(test, "as_high", int(r["as_high"]), "windows")
        save(test, "controls", int(r["controls"]), "windows")
    sky = read("sky_objects")
    d = read("distances", DATA)
    assert len(d) == 1897 and len(sky) == 275
    assert len(read("mismatches", DATA)) == 24
    save(
        "satellites",
        "closest_nearest_epoch",
        min(float(q["near_angle"]) for q in sky),
        "deg",
    )
    save(
        "satellites", "closest_any_epoch", min(float(q["event_deg"]) for q in d), "deg"
    )
    save("satellites", "two_valid_checksums", len(where(d, strict=1)), "records")
    save(
        "satellites",
        "within_one_day",
        int(one(read("coverage"), limit_days=1)["objects"]),
        "objects",
    )
    screening = read("gbt_screening")
    for q in screening:
        name = "_".join(
            ["GBT", q["group"], q["search"], "on" if q["on"] == "1" else "off"]
        )
        save(name, "max", float(q["maximum"]), "score")
        if q["recovered"]:
            save(name, "recovered", int(q["recovered"]), "synthetic_tracks")
    peaks = read("gbt_line_peaks")
    assert len(peaks) == 12
    test = where(read("gbt_cross_prediction"), on=1, training_on=0, degree=2)
    assert len(test) == 6
    delta = max(abs(float(r["residual_Hz"])) for r in test)
    assert delta < float(peaks[0]["bin_Hz"])
    save("GBT_line", "worst_target_error", delta, "Hz")
    save("GBT_line", "bin", float(peaks[0]["bin_Hz"]), "Hz")
    q = one(read("gbt_pair_summary"), degree=2, radius_bins=24)
    for k in ("on", "off", "delta", "se"):
        save("GBT_four_bins", k, float(q[k]), "fraction")
    save("GBT_four_bins", "n_at_least", int(q["n_at_least"]), "sign_choices_of_64")
    save("GBT_area", "nominal", float(read("area")[0]["total_fraction"]), "fraction")
    save(
        "ten_pointings",
        "minimum_corner_gain",
        min(float(q["min_gain"]) for q in read("pointings")),
        "fraction",
    )
    for q in read("gaia_comparison"):
        key = q["release"] + "_error_" + q["max_error"]
        for k in ("cone", "in_cone", "inside", "matches", "retained_in_1977"):
            save(key, k, int(q[k]), "stars")
        for k in ("expected", "weight", "expected_weight"):
            save(key, k, float(q[k]), "stars")
    save(
        "Gaia_precision",
        "at_least_two",
        sum(
            int(q["accurate_hits"]) >= 2
            for q in where(read("gaia_placements"), is_target=0)
        ),
        "placements_of_254",
    )
    for q in where(read("velocities"), direction="negative"):
        if q["receiver_MHz"] not in ("1419.9856", "1420.7256"):
            continue
        for k in ("helio_kms", "lsr_kms", "earth_Hz_s"):
            save(
                "negative_" + q["receiver_MHz"],
                k,
                float(q[k]),
                "Hz/s" if k.endswith("Hz_s") else "km/s",
            )
    for q in where(read("gbt_gas_line"), mode="on", width=2.1, degree=2, half=10):
        for k in ("GASS_K_kms", "GBT_est_K_kms", "sd_control_centers"):
            save("north_parkes", k, float(q[k]), "K km/s")
    for q in where(read("run_pair_stats"), metric="both", controls="all"):
        if q["cap"] in ("1", "4") and q["goal_sec"] in ("0", "28"):
            save(
                "pair_cap_" + q["cap"] + "_offset_" + q["goal_sec"],
                "as_high",
                int(q["all_channels"]),
                "placements_of_295000",
            )
    save(
        "off_channel_2",
        "two_codes_at_least_six",
        sum(int(q["high"]) >= 2 for q in read("neighbors")),
        "windows_of_77",
    )
    save(
        "fixed_frequency",
        "other_rows",
        int(one(read("fixed_tracks"), offset_kHz=0)["other_rows"]),
        "exposures",
    )
    for q in where(read("thermal"), flux_Jy=338):
        save(
            "flux_338_Jy",
            q["major_arcmin"] + "x" + q["minor_arcmin"],
            float(q["brightness_K"]),
            "K",
        )
    save("thermal_10_kHz", "temperature", float(read("thermal")[0]["thermal_K"]), "K")
    fit = read("inversion")[0]
    save("weak_inversion", "excess", float(fit["excess_weighted_eta"]), "fraction")
    for k, unit in [
        ("inv_column_per_slice_cm2", "atoms/cm2"),
        ("path_pc", "pc"),
        ("HI_column_if_weak_pump_cm2", "atoms/cm2"),
        ("Sobs_Jy_1kpc_10kHz", "Jy"),
    ]:
        save("burst", k, float(read("burst_example")[0][k]), unit)
    for q in where(
        read("orbit_constructions"), horn="P", D_km=20000, bx_arcmin=8, by_arcmin=40
    ):
        if float(q["heading_deg"]) > 0:
            save("circular_20000_km", "width", float(q["linear_FWHM_s"]), "s")
    for name in ("present", "empty", "missing"):
        catalogue = read("orbit_sources", ORIGINAL)
        counts = where(catalogue, status=name)
        assert len(counts) == len(where(read("satellites", DATA), file_status=name))
        save("orbit_inventory", name, len(counts), "files")
    timing = read("pointing_tests", DATA)
    for survey in ("HI4PI", "LAB"):
        for field in ("near", "plane"):
            for lag in (-24, 0, 24):
                q = where(timing, field=field, survey=survey, lag_s=lag)
                assert len(q) == (11 if field == "near" else 12)
                for r in q:
                    if lag == 0:
                        other = one(
                            ranks,
                            survey=survey,
                            field=field,
                            day=r["day"],
                            mode="slow",
                            metric="r",
                        )
                        assert r["rank_low"] == other["rank_low"]
                        for k in ("low", "published"):
                            assert abs(float(r[k]) - float(other[k])) < 1.0e-7
                save(
                    survey + "_" + field + "_lag_" + str(lag),
                    "lower_first",
                    sum(r["rank_low"] == "1" for r in q),
                    "dates",
                )
    write("key_results", rows)
    print("Summary contains", len(rows), "values")


def long_tests():
    for name, n in [
        ("flare_phase", 498),
        ("response_checks", 448),
        ("conditioned", 114),
        ("offset_predictions", 24),
        ("gbt_lower_recovery", 488),
    ]:
        assert len(read(name)) == n, name
    cases = np.load(OUT / "passband_cases.npy", allow_pickle=False)
    assert cases.size == 290880
    assert np.sum(cases["accept"]) == sum(
        int(q["accepted"]) for q in where(read("passband"), criterion="accept")
    )
    for r in read("conditioned"):
        assert 0 <= float(r["exact"]) <= float(r["below2"]) <= 1
    print("Checked duration, receiver, passband, offset, line recovery and noise tests")


def compare():
    directory = ROOT / "results"
    paths = sorted(directory.glob("*.tsv"))
    if not (directory / "key_results.tsv").is_file():
        raise ValueError("Missing reference summary")
    count = 0
    for p in paths:
        have, expected = read(p.stem), read(p.stem, directory)
        if (
            len(have) != len(expected)
            or not expected
            or have[0].keys() != expected[0].keys()
        ):
            raise ValueError(f"Row count or column labels differ in {p.name}")
        for i, (a, b) in enumerate(zip(have, expected), 2):
            for k, x in a.items():
                y = b[k]
                if x == y:
                    continue
                try:
                    close = math.isclose(float(x), float(y), rel_tol=2e-9, abs_tol=2e-6)
                except (TypeError, ValueError):
                    close = False
                if not close:
                    raise ValueError(
                        f"{p.name}, row {i}, {k}: calculated {x}, expected {y}"
                    )
        count += len(have)
    print("Matched", count, "rows in", len(paths), "reference tables")
