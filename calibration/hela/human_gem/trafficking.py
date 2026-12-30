"""A separate CD98 trafficking scenario for complete failure of N-core transfer.

Contrast the fixed-composition request with polypeptide synthesis allowed
without its attached N-glycan. Existing SLC3A2 can persist, while newly
made material has uncertain access to the surface. All branches use the
same initial stocks, exposure duration, feed volumes and ATP accounting.
"""

from dataclasses import replace

from runs.hela_gem.adapter import Adapter, shared_cell
from runs.hela_gem.culture import Culture, advance
from runs.hela_gem.files import write_csv, write_json
from runs.hela_gem.material import medium
from runs.hela_gem.maturation import RETAINED, transfers
from runs.hela_gem.observe import measure


def observed(a, sample):
    m = a.maturation
    x = sample.state
    phase, _, _, _ = a.cell.snapshot(x)
    label = x[a.y.cd98]
    stock = phase[2, m.index]
    if min(label, stock - label) < -1e-6:
        raise ArithmeticError("Labeled CD98 must remain a subset of its protein stock")
    row, check, _ = measure(a, sample)
    alloc = a.cell.rhs(sample.time_h, x, sample.inputs, expose=True).allocation
    d, r = alloc.boundary, alloc.result
    return dict(
        time_h=sample.time_h,
        total_cd98_copies=stock * m.copies,
        cd98_made_without_core_copies=label * m.copies,
        cd98_fraction_made_without_core=m.fraction(label, phase[2]),
        retained_heavy_activity=m.competence(label, phase[2]),
        LAT1_sites=d.active[a.enzymes.i["LAT1"]],
        xCT_sites=d.active[a.enzymes.i["xCT"]],
        LAT1_capacity_fmol_h=d.capacity[a.enzymes.i["LAT1"]],
        LAT1_spare_fmol_h=r.spare_lat,
        glycan_transfer_fmol_h=transfers(r),
        coverage_limited_sites_fmol_h=d.request.glycan_sites * r.scale,
        max_energy_residual_pmol=abs(check["atp_offer_error_pmol"]),
        **{
            k: row[k]
            for k in (
                "cells",
                "translation_aa_s",
                "growth_h",
                "protein_pg",
                "leucine_in_fmol_h",
                "leucine_free_fmol",
                "leucine_in_pmol",
                "glutamine_in_pmol",
                "incorporated_pmol",
                "oxygen_pmol",
                "atp_made_pmol",
                "atp_paths_pmol",
                "GSH_fmol",
                "active_constraints",
            )
        },
    )


def maturation(out, *, policy, interval, rtol, report):
    c = shared_cell()
    opts = dict(interval=interval, rtol=rtol)
    a = Adapter(c, policy, cd98_retained=RETAINED)
    report("CD98 maturation, common pre-exposure")
    start = advance(a, Culture.start(a), 8, **opts).end
    stop = replace(policy, enzyme_fractions="DPM1=0")
    relaxed = replace(stop, glycan_occupancy=0.0)
    rows = []
    scenarios = {}
    # An occupancy of zero removes the *requirement* because failed
    # transfer is allowed. DPM1 remains unavailable. No other recipe,
    # degradation rate, protein abundance or shared budget is changed.
    for key, p, retained in (
        ("fed", policy, RETAINED),
        ("fixed_composition", stop, RETAINED),
        ("chains_permitted", relaxed, RETAINED),
        ("no_trafficking_penalty", relaxed, 1.0),
        ("full_trafficking_penalty", relaxed, 0.0),
    ):
        report(f"CD98 maturation, {key}")
        treated = Adapter(c, p, cd98_retained=retained)
        normal = Adapter(c, policy, cd98_retained=retained)
        branch = start.renew(treated, medium())
        exposed = advance(treated, branch, 24, **opts)
        release = exposed.end
        if key == "chains_permitted":
            # Carry a labeled subpopulation through a genuine disk restart.
            path = out / "cd98_exposed.json"
            release.save(path, treated)
            reload_adapter, release = Culture.load(path)
            if release.state[reload_adapter.y.cd98] != exposed.end.state[treated.y.cd98]:
                raise ArithmeticError("Lost protein label at restart")
        recovery = advance(normal, release.renew(normal, medium()), 32, **opts)
        for phase, adapter, segment in (
            ("exposure", treated, exposed),
            ("recovery", normal, recovery),
        ):
            rows.extend(
                dict(case=key, phase=phase, **observed(adapter, s)) for s in segment.samples
            )
        scenarios[key] = dict(
            enzyme_fractions=p.enzyme_fractions,
            occupancy_required=p.glycan_occupancy,
            retained_heavy_contribution=retained,
        )
        write_csv(out / "cd98.csv", rows)
    write_json(
        out / "cd98.json",
        dict(
            cases=scenarios,
            hours="Common complete medium to 8 h. Renew and expose for 16 h. Renew and restore DPM1 with the reference occupancy for 8 h.",
            evidence="https://doi.org/10.1038/s41598-022-18779-4 Figure 7B, HEK293, mutant versus WT CD98 total histidine uptake. The HeLa effect is unknown.",
            assumption="Allow chains without N-glycans in the relaxed cases. The tag uses the parent cohort synthesis, loss and dilution. No additional degradation. Share one effective CD98 budget across xCT and LAT1, with xCT first.",
            interpretation="An assumed effect on transporter competence. No new growth, viability or ER-stress law. The fixed case identifies grouping dependence.",
            units="Time in h, copies per live cell, single-cell rates per hour unless marked per second, cumulative pmol per well.",
            **opts,
        ),
    )
