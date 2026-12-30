"""Same-publication transfer of the new growth response to WT cell counts."""

import json

from .density_release import assay, compare, HERE
from .density_transfer import LOCK
from .measures import digest, read, write, write_json


def release(dest=HERE):
    cfg = json.loads((LOCK / "settings.json").read_text())
    path = LOCK / "predictions.csv"
    if digest(path) != cfg["prediction_sha256"]:
        raise ValueError("Predictions changed")
    metrics, summary, pts = compare(read(path), assay("hela_wt"))
    for name, rows in (("wt_rates", metrics), ("wt_metrics", summary), ("wt_points", pts)):
        write(dest / (name + ".csv"), rows)
    write_json(
        dest / "wt_context.json",
        dict(
            source=cfg["source"],
            role="Fig 6c WT transfer after Fig 6b untreated. Not an independent laboratory.",
            reference="unrestricted",
            revision="density",
            alternative="constant_72",
            limits="Assume the same initial occupancy and nutrient conditions. Object counts are "
            "normalized percentages. Initial numbers, segmentation, correlations among source "
            "columns and comparability of plating are uncertain. This comparison cannot identify "
            "contact inhibition or distinguish growth from changing survival or detectability.",
        ),
    )
    for r in summary:
        if r["compared"] == "mean":
            print(
                r["scenario"], round(r["mae"], 4), round(r["endpoint"], 3), round(r["observed"], 3)
            )


if __name__ == "__main__":
    release()
