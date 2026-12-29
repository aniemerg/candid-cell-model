"""A cytosolic U39 cohort competes with glutamine charging.

R-HSA-8870289 and PMID 38996458 Fig 1 support human dimeric PUS3
acting on glutamine tRNA. Assume the free l05_snat1 cohort is U39
before charging. Count accessible sites on assembled dimers. Only
uncharged tRNA can bind. Keep the same QARS1 rate for both forms,
so any delay follows from binding. Ignore position 38 and other clients.

Vary active PUS3 at matched glutamine and ATP. Count tRNA across free,
bound, modified and charged, including any PUS7 export. Each conversion
retains the RNA and consumes no cosubstrate. QARS1 merges both forms.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions import l05_snat1 as q
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class GlnIsomerization(Component):
    source = (
        "Human PUS3 binds tested tRNAs at 0.7–1.5 micromolar in vitro. "
        "Use illustrative 1 U dissociation midpoint without absolute "
        "concentration calibration. Assume 1 T mean time for isomerization "
        "and up to 3 pools/T access as in PUS7. Protect occupied sites."
    )
    enzyme: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    ligase: Stock = reads_amount(U)
    gln: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    amp: Stock = reads_amount(U)
    ppi: Stock = reads_amount(U)
    charged: Stock = reads_amount(U)
    ceiling = parameter(3 / T, nonnegative=True)
    sites = share(enzyme, capacity=ceiling * enzyme, grant=proportional)
    carriers = share(free, capacity=ceiling * free, grant=proportional)
    binding = parameter(1 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    charge = parameter(1 / (U * U * U * T), nonnegative=True)
    capture = cycle(rate=binding * enzyme * free, per_cycle=[move(1, enzyme, bound), spend(1, free)])
    return_free = cycle(rate=off * bound, per_cycle=[move(1, bound, enzyme), form(1, free)])
    isomerize = cycle(rate=turnover * bound, per_cycle=[move(1, bound, enzyme), form(1, modified)],
                      publish_extent=True)
    load = cycle(rate=charge * ligase * modified * gln * atp,
                 per_cycle=[move(1, modified, charged), spend(1, gln), move(1, atp, amp), form(1, ppi)],
                 publish_extent=True)


active = cell.stock(cytosol, "free_pus3_sites", U)
bound = cell.stock(cytosol, "pus3_bound_gln_trna", U)
modified = cell.stock(cytosol, "gln_trna_psi39", U)
reaction = GlnIsomerization(enzyme=active, free=q.trna, bound=bound, modified=modified,
                            ligase=q.qars1, gln=q.glutamine, atp=q.atp_c, amp=q.amp, ppi=q.ppi, charged=q.charged)
supply = synthesis(active, 0 * U / T, source="Optional new sites on dimeric PUS3 in a selected U39 cohort.")
loss = degradation(active, 0.1 / T, source="Borrow free PUS7 lifetime of 10 T.")
parts: tuple[Component, ...] = (reaction, supply, loss)
start: dict[Stock, Quantity] = {active: 0 * U, bound: 0 * U, modified: 0 * U}
