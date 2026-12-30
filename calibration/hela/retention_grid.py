"""Joint finite-availability candidates. All the target studies are now development data.

Each run is a physical well at the same protein concentration over time.
The cell model subsequently exercises the selected alternatives with actual
translation, ATP demand and protein synthesis. No likelihood for gel pixels.
"""

from dataclasses import dataclass, asdict, replace
from itertools import product
import json

from runs.hela import salvage as s
from .measures import FROZEN, OUT, digest, write, write_json
from .qdata import DOSES, TIMES, LABELS, assays

DOSE = (1, 5, 10, 25, 50, 75, 100, 250)
OPTIONS = json.loads((FROZEN / "retention/settings.json").read_text())["options"]
HUNG = OPTIONS["cellular_only"]
CELLS = HUNG["initial_cells"]
PHOS = HUNG["kinetics"]["phosphorylation_h"]
KEYS = (
    "fraction_His",
    "fraction_Asn",
    "medium_q_pmol",
    "medium_Q_pmol",
    "cytosol_q_pmol",
    "cytosol_Q_pmol",
    "cytosol_Q5MP_pmol",
    "bound_pmol",
    "retired_glycosides_pmol",
    "well_error_pmol",
    "min_physical",
)


@dataclass(frozen=True)
class Scenario:
    # All modifiers are explicit assumptions. The cells and the kinase
    # are aliases inferred from Hung 4I at the initial capacity.
    cells: float = CELLS
    receptor_scale: float = 1.0
    import_scale: float = 1.0
    q_release: float = 1.8
    Q_release: float = 0.0
    exposure: float = 1.0
    Q_phos: float = PHOS
    feedback: float = 0.0

    def set(self, form, dose, genotype="WT"):
        exposure = dose * self.exposure if form == "q" else 0.0
        return s.Exposure(
            base_nm=exposure,
            nucleoside_nm=dose if form == "Q" else 0.0,
            initial_cells=self.cells,
            genotype=genotype,
        )

    def kinetics(self):
        return s.Salvage(
            capacity_scale=self.import_scale,
            q_export_h=self.q_release,
            Q_export_h=self.Q_release,
            phosphorylation_h=self.Q_phos,
            feedback_inv_uM=self.feedback,
        )

    def profile(self):
        """Move the four tRNAs together, within the short-pulse turnover budget.

        Keep composition and affinities fixed. Increase exchange turnover per
        occupied enzyme and glyco kcats by the same factor for this second
        *hypothesis*. 1.75 × 15.89 = 27.80 h^-1 is below the Tyr reference
        29.52 h^-1. Glycosylation and q-uptake are effective parameters.
        """
        p = s.reference()
        u = self.receptor_scale
        chem = replace(
            p.pulse, pools=tuple(u * x for x in p.pulse.pools), kcat_h=p.pulse.kcat_h * u
        )
        return replace(p, pulse=chem, glyco_h=tuple(u * x for x in p.glyco_h))


def possibilities():
    # Equal counts between studies are not known. Cross with two generic
    # count alternatives. The common carrier multiplier includes residual q.
    out = [Scenario(), Scenario(cells=250000, Q_phos=1.0)]
    for cells, u, importer, release, outward, inlet in product(
        (250_000.0, CELLS, 1_000_000.0),
        (1.0, 1.75),
        (0.12, 0.3, 1.0, 1.75),
        (0.2, 0.9, 1.8, 4.0),
        (0.0, 0.2),
        (1.0, 0.5),
    ):
        # The last alternative treats ~50% KO medium recovery in S9 specifically
        # as a reduction in biologically available q. Never mix this up with
        # detector recovery, which does not reduce substrate offered.
        v = Scenario(cells, u, importer, release, outward, inlet)
        out.append(v)
        # Additional sensitivity to kinase activity and feedback at baseline
        # delivery, constrained in size. No unrestricted per-dose fitted rate.
        if cells == CELLS and importer in (0.3, 1.0) and release in (0.9, 1.8):
            out.extend((replace(v, Q_phos=0.1), replace(v, Q_phos=1.0), replace(v, feedback=0.1)))
    return list(dict.fromkeys(out))


def individual(v, form, dose, genotype="WT", rtol=2e-6):
    w = v.set(form, dose, genotype)
    return s.solve(w, [24.0, 48.0], v.kinetics(), profile=v.profile(), rtol=rtol)


def compute(folder=OUT / "retention_grid"):
    library = possibilities()
    write(folder / "parameters.csv", [dict(model=i, **asdict(v)) for i, v in enumerate(library)])
    obs = assays()
    rows = []
    seen = {}
    for i, v in enumerate(library):
        for form, dose in product(("q", "Q"), DOSE):
            cache_key = (replace(v, exposure=1.0) if form == "Q" else v, form, dose)
            if cache_key not in seen:
                seen[cache_key] = individual(v, form, dose)
            for r in seen[cache_key]:
                rows.append(
                    dict(
                        model=i,
                        form=form,
                        dose_nM=dose,
                        time_h=r["time_h"],
                        **{key: r[key] for key in KEYS},
                    )
                )
        if i % 50 == 0:
            print("well scenarios", i, "of", len(library), flush=True)
    write(folder / "wells.csv.gz", rows)
    checked = {}
    pulses = []
    for i, v in enumerate(library):
        # Zhang culture differs. Transfer the intrinsic detection and export
        # hypotheses, retain .25M inoculum, nominal external dose, unchanged
        # scaled preparation-specific uptake capacity. Also force the same
        # per-cell capacity as the corresponding Burtnyak candidate.
        for cross in (True, False):
            u = replace(
                v,
                exposure=1.0,
                cells=250_000.0,
                import_scale=v.import_scale if cross else v.receptor_scale,
            )
            if u not in checked:
                rec = []
                pr = u.profile()
                for j, dose in enumerate(DOSES):
                    w = u.set("q", dose)
                    start = s.initial(pr, obs.initial[j], well=w)
                    trial = s.solve(w, TIMES, u.kinetics(), profile=pr, start=start, rtol=2e-6)
                    for m, r in enumerate(trial[1:], 1):
                        rec.append(
                            dict(
                                dose_nM=dose,
                                time_h=TIMES[m],
                                **{t: r["fraction_" + t] for t in LABELS},
                            )
                        )
                checked[u] = rec
            pulses.extend(dict(model=i, common_import=int(cross), **r) for r in checked[u])
    write(folder / "pulses.csv.gz", pulses)
    write_json(
        folder / "scope.json",
        dict(
            n=len(library),
            intent="Retrospective tension between early Zhang fractions, long Burtnyak "
            "gel fractions and the mass recovered in the two experiments. No new blind data.",
            source="Burtnyak Fig S9 and S10, Fig 4D/E, Zhang Figs S2 and S3, Hung Fig 4I",
            concentration="Separate 2 mL culture wells. Vary starting count for Burtnyak. "
            "All predictions use a proliferating 24.67 h reference. "
            "Long exposure may violate this constant-growth assumption.",
            base="Scenario 0 Hung-alias kinetics. Scenario 1 original integrated reference.",
            pulse="Zhang .25 million at start, 2 mL, measured initial fractions. "
            "common_import=1 forces the identical per-cell entry rate across cultures. "
            "0 scales the Zhang reference entry with the tRNA total independently of "
            "its value in the separate long-exposure experiment.",
            parameter_sha256=digest(folder / "parameters.csv"),
            prediction_sha256=digest(folder / "wells.csv.gz"),
            pulse_sha256=digest(folder / "pulses.csv.gz"),
        ),
    )


if __name__ == "__main__":
    compute()
