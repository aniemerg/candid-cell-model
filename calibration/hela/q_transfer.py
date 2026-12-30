"""HeLa His modification on the Tuorto Fig 1C dose series."""

from dataclasses import replace

from runs.hela.preparations import PREPARATIONS
from runs.hela import salvage as s
from runs.hela.profile import scaled_profile
from .measures import FROZEN, digest, write, write_json

LOCK = FROZEN / "q_transfer"
DOSES = (0.0, 0.2, 2.0, 20.0, 200.0, 2000.0)
TIMES = (6.0, 12.0, 24.0, 48.0, 72.0)


def predict(folder=LOCK):
    records = []
    for name, prep in PREPARATIONS.items():
        pr = scaled_profile(prep.trna_scale)
        for label, count, volume in (
            ("native", prep.initial_cells, 2.0),
            ("sparse", 250000.0, 2.0),
            ("large_bath", prep.initial_cells, 2000.0),
        ):
            for d in DOSES:
                w = s.Exposure(base_nm=d, initial_cells=count, medium_ml=volume)
                rows = s.solve(w, TIMES, prep.kinetics, profile=pr, rtol=2.0e-8)
                for r in rows:
                    records.append(
                        dict(
                            preparation=name,
                            bath=label,
                            initial_cells=count,
                            medium_ml=volume,
                            dose_nM=d,
                            hours=r["time_h"],
                            His_fraction=r["fraction_His"],
                            Asn_fraction=r["fraction_Asn"],
                            q_left_nM=r["medium_q_pmol"] / volume,
                            q_error_pmol=r["well_error_pmol"],
                        )
                    )
    write(folder / "prediction.csv", records)
    write_json(
        folder / "settings.json",
        dict(
            doi="10.15252/embj.201899777",
            target="Fig 1C. HeLa SF plus q. Exclude HCT116, serum and imposed SF zero.",
            status="Known from caption that 20 nM is sufficient. Other lane heights unquantified "
            "as of forecast. Different laboratory, unspecified incubation, serum-free protocol.",
            primary="late",
            bath="native",
            hours=48.0,
            basis="Long serum-free dose series, choose the previous 48 h preparation. "
            "Other durations and starting counts are scenarios. Large bath approximates "
            "buffered q. No claim of a literal 2 L culture.",
            assay="Modified/(modified+unmodified) background-corrected band signal. Score the "
            "five positive lanes including two weak doses, with each dose weighted equally. "
            "Report a control contrast anchored at SF and 2000 nM as sensitivity. "
            "The threshold-only rule gives 1 starting at 20 nM, otherwise 0. "
            "A 2 nM one-site midpoint rule is an illustrative smooth alternative.",
            caveat="The gel could be nonlinear. No uncertainty model for a population. "
            "The article does not give a usable duration or a starting cell count.",
            prediction_sha256=digest(folder / "prediction.csv"),
        ),
    )


if __name__ == "__main__":
    predict()
