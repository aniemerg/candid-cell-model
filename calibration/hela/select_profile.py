"""Select the physical pulse scenario using omitted S2 curves and times.

Hold the four-pool sum at 2 µM as in the equal-pool comparison. The
array sets ratios, not the total. Evaluate the kinetic alternatives and
retain the measured glycosyltransferase Km scales as an explicit biological
choice, reporting the first-order rival alongside in outputs/glyco.
"""
import json

from .measures import OUT, DATA, digest, read, write, write_json
from .qdata import DOSES, assays
from .glyco import donor_factor, enzyme_amounts
from runs.hela.profile import PARAMETERS


def choose(output=OUT, dest=PARAMETERS):
    scores, candidates = [], {}
    for folder in ("pulse", "pulse_revision", "accessibility"):
        base = output / folder
        models = json.loads((base / "fits.json").read_text())["models"]
        times = {r["model"]: float(r["mae"]) for r in read(base/"omitted_time_summary.csv")} if (
            base/"omitted_time_summary.csv").exists() else {}
        for r in read(base/"omitted_summary.csv"):
            name = r["model"]
            fit = models[name]
            if fit["model"] is None or name in candidates:
                continue
            info = fit["model"]
            if info.get("ramp_h", 0.) or name == "acid_signal" or fit["limit"]:
                continue
            candidates[name] = info
            scores.append(dict(model=name, curve_mae=float(r["mae"]), time_mae=times.get(name),
                               max_fraction=float(r["worst"]), bracket_hits=r["bracket_hits"]))
    selected = min(scores, key=lambda row: row["curve_mae"])
    name = selected["model"]
    pulse = candidates[name]
    glyco = json.loads((output / "glyco/fits.json").read_text())["models"][name]["saturating"]
    kcat = glyco["capacity"] / (donor_factor() * enzyme_amounts())
    starts = assays().initial
    write(output/"pulse/selection.csv", scores)
    write_json(dest, dict(
        model=name, units="1 T = h, 1 U = 0.94 amol. Pulse concentration in µM; external dose nM.",
        data_sha256=digest(DATA / "zhang/measurements.csv"),
        pulse=pulse, assumed_surface_fraction=.5,
        glyco_turnover_h_inv=kcat.tolist(),
        glyco_note="Effective assuming all estimated chains active, GDP-Man 5 and UDP-Gal 30 uM.",
        initial_fractions={str(d): v.tolist() for d, v in zip(DOSES, starts)},
        order="Total His, Asn, Asp, Tyr, then APB Asp-Q and Tyr-Q subset fractions.",
        provenance="calibration.hela.select_profile, retrospective development on Zhang Fig S2 and S3"))
    print(selected)
    return name


if __name__ == "__main__":
    choose()
