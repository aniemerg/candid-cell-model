"""A pulse of secretory membrane uses shared NSF and ATP.

Follow vesicle equivalents separately from the COPII protein tracer.
Mobile + tethered + fused membrane, free + occupied tether capacity and
ready + cis SNARE sets are each conserved. A second fusion round draws on
the same ATP supply as Golgi SNARE recycling.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l11_cog import SnareReuse, nsf
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Exocyst(Component):
    source = (
        "R03 CPX-4944 Description, ECO:0005547, all subunit counts unresolved. "
        "PMID 23690179, live-cell imaging of tagged Sec8 in mammalian cells "
        "supports retaining exocyst on vesicles through fusion. Borrow this "
        "ordering for EXOC6B complexes without assigning isoform kinetics. "
        "Assume one effective site per vesicle, implicit PI(4,5)P2 and "
        "stable preassembled sites over the pulse. Synthetic rates yield "
        "comparable capture and fusion times at the starting capacities."
    )
    mobile: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    membrane: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    cis: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    pairing = parameter(2 / (U * T), nonnegative=True)
    tether = cycle(
        rate=capture * mobile * free,
        per_cycle=[spend(1, mobile), spend(1, free), form(1, bound)],
        publish_extent=True,
    )
    fuse = cycle(
        rate=pairing * bound * ready,
        per_cycle=[spend(1, bound), spend(1, ready), form(1, membrane),
                   form(1, free), form(1, cis)],
        publish_extent=True,
    )


mobile = cell.stock(cytosol, "secretory_membrane_vesicles", U)
free = cell.stock(cytosol, "free_exoc6b_exocyst", U)
held = cell.stock(cytosol, "exocyst_tethered_vesicles", U)
fused = cell.stock(cytosol, "secretory_membrane_delivered", U)
ready = cell.stock(cytosol, "surface_ready_snare_sets", U)
cis = cell.stock(cytosol, "surface_cis_snare_sets", U)
delivery = Exocyst(mobile=mobile, free=free, bound=held, membrane=fused, ready=ready, cis=cis)
reuse = SnareReuse(nsf=nsf, cis=cis, ready=ready, atp=atp_c, adp=adp_c).named("surface_nsf")
parts: tuple[Component, ...] = (delivery, reuse)
# Illustrative excess of membrane over sites makes reuse limiting.
start: dict[Stock, Quantity] = {
    mobile: 1 * U, free: 0.5 * U, held: 0 * U, fused: 0 * U,
    ready: 0.25 * U, cis: 0 * U,
}
