"""Reversible apical sulfate/oxalate exchange supplies PAPSS1.

P50443 RHEA:72275. PMID 20219950 human SLC26A2 in Xenopus oocytes
reported external sulfate half-response 1.58 +/- 0.44 mM against
internal oxalate and external oxalate 0.14 +/- 0.11 mM against
internal sulfate. Use only this electroneutral 1:1 mode at permissive
pH, in an illustrative epithelium with both sulfate carriers present.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, proportional, reads_amount, share
from runs.contributions.l08_slc13a1 import inside, outside
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class DivalentExchange(Component):
    source = (
        "Use l08_slc13a1 scale of 10 mM/U on both sides with equal "
        "effective volumes. Mirror half-responses internally and assume "
        "competitive occupancy per side. Symmetric rates cancel at equal "
        "ion products before allocation. Borrow SLC13A1 maximal rate. "
        "Permit combined low-load demands at unit carriers."
    )
    carrier: Stock = reads_amount(U)
    so: Stock = reads_amount(U)
    si: Stock = reads_amount(U)
    xo: Stock = reads_amount(U)
    xi: Stock = reads_amount(U)
    ks = parameter(0.158 * U, within=(0.001, 1000))
    kx = parameter(0.014 * U, within=(0.001, 1000))
    turnover = parameter(0.1 / T, nonnegative=True)
    limit = parameter(4 / T, nonnegative=True)
    external = share(so, capacity=limit * so, grant=proportional)
    internal = share(si, capacity=limit * si, grant=proportional)
    _capacity = turnover * carrier / (1 + so / ks + xo / kx) / (1 + si / ks + xi / kx)
    inward = cycle(rate=_capacity * so / ks * xi / kx,
                   per_cycle=[move(1, so, si), move(1, xi, xo)], publish_extent=True)
    outward = cycle(rate=_capacity * si / ks * xo / kx,
                    per_cycle=[move(1, si, so), move(1, xo, xi)], publish_extent=True)


carrier = cell.stock(cytosol, "apical_slc26a2", U)
oxalate = cell.stock(cytosol, "oxalate", U)
external = cell.stock(cytosol, "external_oxalate", U)
route = DivalentExchange(carrier=carrier, so=outside, si=inside, xo=external, xi=oxalate)
parts: tuple[Component, ...] = (
    route,
    synthesis(carrier, 0.05 * U / T, source="Steady insertion matching apical SLC13A1."),
    degradation(carrier, 0.05 / T, source="Borrow SLC13A1 20 T mean lifetime."),
)
# At matched bath sulfate shift a finite oxalate pulse between sides.
# Compare PAPS formation and sodium uptake. Oxalate total is conserved.
# External oxalate gain equals net sulfate uptake through this carrier.
start: dict[Stock, Quantity] = {carrier: 1 * U, oxalate: 0 * U, external: 0 * U}
