"""Make a standalone explorer from finished study CSVs. Standard library only."""

import csv
import json
from argparse import ArgumentParser
from pathlib import Path

# Linear conversions keep the plotted values in a convenient range.
# Only fields with counterparts in the earlier host get a coarse series.
FIELDS = {
    "translation_aa_s": ("Translation", "million residues / live cell / s", 1e-6, 3),
    "cells": ("Living population", "live cells / well", 1, 0),
    "incorporated_pmol": ("Protein incorporation", "nmol residues / well", 1e-3, 3),
    "growth_h": ("Gross growth rate", "% / h", 100, 3),
    "protein_pg": ("Active protein", "pg / live cell", 1, 2),
    "leucine_mM": ("Medium leucine", "µM", 1e3, 3),
    "leucine_free_fmol": ("Free leucine", "fmol / live cell", 1, 5),
    "leucine_in_pmol": ("Leucine entry", "nmol / well", 1e-3, 3),
    "recycled_pmol": ("Recovered residues", "nmol / well", 1e-3, 3),
    "ups_pending_fmol": ("Awaiting proteasomes", "fmol residues / live cell", 1, 3),
    "glucose_net_pmol": ("Glucose use", "nmol / well", 1e-3, 3),
    "glutamine_in_pmol": ("Net glutamine entry", "nmol / well", 1e-3, 3),
    "lactate_out_pmol": ("Lactate release", "nmol / well", 1e-3, 3),
    "oxygen_pmol": ("Oxygen use", "nmol / well", 1e-3, 3),
    "atp_made_pmol": ("ATP production", "nmol equivalents / well", 1e-3, 3),
    "atp_protein_pmol": ("Translation ATP", "nmol equivalents / well", 1e-3, 3),
    "atp_paths_pmol": ("Additional pathway ATP", "nmol equivalents / well", 1e-3, 3),
    "energy_charge": ("Adenylate charge", "fraction", 1, 5),
    "rna_pmol": ("RNA synthesis", "nmol bases / well", 1e-3, 3),
    "dna_pmol": ("DNA requirement paid", "nmol bases / well", 1e-3, 3),
    "pc_pmol": ("Phosphatidylcholine made", "nmol / well", 1e-3, 3),
    "GSH_fmol": ("Glutathione", "fmol / live cell", 1, 3),
    "FA_made_pmol": ("Fatty acids made", "nmol C16 equivalents / well", 1e-3, 3),
    "sterol_pmol": ("Sterol uptake", "pmol / well", 1, 2),
    "riboflavin_pmol": ("Riboflavin uptake", "pmol / well", 1, 3),
    "albumin_leucine_pmol": ("Leucine released from albumin", "pmol / well", 1, 3),
    "induced_leucine_pmol": ("Leucine from induced degradation", "pmol / well", 1, 3),
    "autophagy_signal": ("Leucine-sensitive autophagy", "activity fraction", 1, 3),
    "lysosomal_albumin_fmol": ("Lysosomal albumin", "amol / live cell", 1000, 3),
    "nicotinamide_pmol": ("Nicotinamide uptake", "pmol / well", 1, 3),
    "inositol_pmol": ("Inositol uptake", "pmol / well", 1, 3),
    "whole_network_ATP_pmol": ("Full allocation · ATP draw", "nmol equivalents / well", 1e-3, 3),
    "whole_network_O2_pmol": ("Full allocation · oxygen draw", "pmol / well", 1, 3),
}


def rows(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def curves(file, group=None, renewals=None):
    # Keep both sides of jumps when the intervention study sampled both.
    # For the main study and sensitivity, add only known recipe values at
    # the instant of feed. Never interpolate a missing rate measurement.
    data = {}
    for r in rows(file):
        key = r[group] if group else "coarse"
        t = float(r["time_h"])
        arm = data.setdefault(key, {})
        for field, (_, _, factor, _) in FIELDS.items():
            if field not in r and group:
                raise KeyError(f"{file} lacks {field}")
            if field in r:
                points = arm.setdefault(field, [])
                points.append([t, float(f"{factor * float(r[field]):.9g}")])
                if field == "leucine_mM" and renewals and (key, t) in renewals:
                    points.append([t, renewals[key, t]])
    return data


def build(directory):
    """The matched study is sufficient. Add other protocols as they finish."""
    matched = directory / "matched"
    feeds = {
        (r["arm"], float(r["time_h"])): 1000 * float(r["L_mM"])
        for r in rows(matched / "feeds.csv")
        if float(r["time_h"]) > 0
    }
    data = dict(
        fields=FIELDS,
        matched=curves(matched / "trajectory.csv", "arm", feeds) | curves(matched / "coarse.csv"),
    )
    if (directory / "projection/trajectory.csv").is_file():
        data["projection"] = curves(directory / "projection/trajectory.csv", "arm", feeds)
    if (directory / "finite_bath_coarse.csv").is_file():
        data["finite"] = curves(directory / "finite_bath.csv", "case") | curves(
            directory / "finite_bath_coarse.csv"
        )
    if (directory / "interventions.json").is_file():
        interventions = json.loads((directory / "interventions.json").read_text())
        data["challenges"] = curves(directory / "interventions.csv", "case")
        data["changes"] = interventions["changes"]
    if (directory / "sensitivity_timeseries.csv").is_file():
        settings = json.loads((directory / "sensitivity_settings.json").read_text())
        repeated = {(case, t): v for case in settings for t, v in [(8, 0), (16, 800)]}
        data["sensitivity"] = curves(directory / "sensitivity_timeseries.csv", "case", repeated)
        data["settings"] = {
            case: {
                k: v
                for k, v in (
                    row["policy"] | {"interval_h": row["interval_h"], "rtol": row["rtol"]}
                ).items()
                if v != settings["base"]["policy"].get(k, settings["base"].get(k))
            }
            for case, row in settings.items()
        }
    if (directory / "bruhat_score.json").is_file():
        score = json.loads((directory / "bruhat_score.json").read_text())
        data["dose"] = [
            [
                float(r[k])
                for k in ("dose_uM", "observed_pct", "well_pct", "per_live_pct", "coarse_pct")
            ]
            for r in rows(directory / "bruhat.csv")
        ]
        data["errors"] = [score[k]["mae_pp"] for k in ("gem", "coarse")]
    return data


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, default=Path(__file__).parent / "results")
    parser.add_argument(
        "--output", type=Path, help="Default writes response.html in the input folder."
    )
    args = parser.parse_args()
    target = args.output or args.input / "response.html"
    payload = json.dumps(build(args.input), separators=(",", ":"), allow_nan=False).replace(
        "<", r"\u003c"
    )
    template = Path(__file__).with_name("view.html").read_text()
    target.write_text(template.replace("/*STUDY*/", payload))
    print(target)


if __name__ == "__main__":
    main()
