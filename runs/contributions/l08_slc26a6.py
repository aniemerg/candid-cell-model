"""Q9BXS9. Prefer reconstituted human SLC26A6 (Tippett et al.,
eLife 87178 Fig 1) over the alternative RHEA:72207 two-base mode.
Use one chloride per bicarbonate or oxalate at zero clamped voltage.
MAR06530 suggests two sulfate per chloride. Instead assume the
same one-for-one mode for sulfate as for divalent oxalate (one
net negative charge with either divalent). Human stoichiometry
remains uncertain. PMID 15548529 reported weak sulfate flux in
human SLC26A6 oocyte assays relative to mouse. Use one tenth
of the other turnover rates as a low-activity sensitivity case.
Compare PAPSS1 supply during outward sulfate drive and count one
chloride entering per sulfate exiting.
Human-GEM MAR08736 adds direct oxalate for sulfate exchange.
Assume one divalent ion in each direction instead of its 1:2 proposal,
consistent with successive single-site chloride exchanges. This
allows sulfate uptake even at zero chloride when oxalate is available.
Count each ion across apical bath and cytosol, with one active site
per protomer of a mature dimer. No inferred pH or voltage dynamics.

Compare PAPSS1 and CAD flux at fixed internal oxalate pulse with and
without surface SLC26A6. SLC26A2 competes for the same finite oxalate,
and exporting bicarbonate draws from the CAD substrate pool.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, proportional, reads_amount, share
from runs.contributions.l02_slc26a2 import external, oxalate
from runs.contributions.l08_slc13a1 import inside as sulfate, outside as sulfate_out
from runs.contributions.l12_slc26a3 import bicarbonate, chloride_in, chloride_out, outside
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ApicalExchange(Component):
    source = (
        "Assume symmetric competitive occupancy in equal volumes. "
        "Borrow DRA unit chloride and bicarbonate scales, SLC26A2 "
        "oxalate scale (0.14 mM at 10 mM/U), turnover and access ceiling. "
        "No direct oxalate/bicarbonate counterflow included."
    )
    carrier: Stock = reads_amount(U)
    ci: Stock = reads_amount(U)
    co: Stock = reads_amount(U)
    bi: Stock = reads_amount(U)
    bo: Stock = reads_amount(U)
    xi: Stock = reads_amount(U)
    xo: Stock = reads_amount(U)
    si: Stock = reads_amount(U)
    so: Stock = reads_amount(U)
    # Borrow SLC26A2 sulfate midpoint 1.58 mM at 10 mM/U.
    ks = parameter(0.158 * U, within=(0.001, 1000))
    relative = parameter(0.1, within=(0, 1))
    half = parameter(1 * U, within=(0.001, 1000))
    kx = parameter(0.014 * U, within=(0.001, 1000))
    turnover = parameter(0.1 / T, nonnegative=True)
    limit = parameter(4 / T, nonnegative=True)
    internal = share(xi, capacity=limit * xi, grant=proportional)
    external = share(xo, capacity=limit * xo, grant=proportional)
    _inner = 1 + (ci + bi) / half + xi / kx + si / ks
    _outer = 1 + (co + bo) / half + xo / kx + so / ks
    _scale = turnover * carrier / _inner / _outer
    swap_out = cycle(rate=_scale * relative * xi / kx * so / ks,
                     per_cycle=[move(1, xi, xo), move(1, so, si)], publish_extent=True)
    swap_in = cycle(rate=_scale * relative * xo / kx * si / ks,
                    per_cycle=[move(1, xo, xi), move(1, si, so)], publish_extent=True)
    export_sulfate = cycle(rate=_scale * relative * co / half * si / ks,
                           per_cycle=[move(1, co, ci), move(1, si, so)], publish_extent=True)
    import_sulfate = cycle(rate=_scale * relative * ci / half * so / ks,
                           per_cycle=[move(1, ci, co), move(1, so, si)], publish_extent=True)
    export_base = cycle(rate=_scale * co / half * bi / half,
                        per_cycle=[move(1, co, ci), move(1, bi, bo)], publish_extent=True)
    import_base = cycle(rate=_scale * ci / half * bo / half,
                        per_cycle=[move(1, ci, co), move(1, bo, bi)], publish_extent=True)
    export_oxalate = cycle(rate=_scale * co / half * xi / kx,
                           per_cycle=[move(1, co, ci), move(1, xi, xo)], publish_extent=True)
    import_oxalate = cycle(rate=_scale * ci / half * xo / kx,
                           per_cycle=[move(1, ci, co), move(1, xo, xi)], publish_extent=True)


carrier = cell.stock(cytosol, "apical_slc26a6", U)
route = ApicalExchange(carrier=carrier, ci=chloride_in, co=chloride_out, bi=bicarbonate,
                       bo=outside, xi=oxalate, xo=external, si=sulfate, so=sulfate_out).named("slc26a6_apicalexchange")
parts: tuple[Component, ...] = (
    route,
    synthesis(carrier, 0 * U / T, source="Optional apical delivery in protomer equivalents."),
    degradation(carrier, 0.1 / T, source="Borrow DRA mean residence of 10 T."),
)
start: dict[Stock, Quantity] = {carrier: 0 * U}
