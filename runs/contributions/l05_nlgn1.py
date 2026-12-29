"""Q8N2Q7 NLGN1. A finite surface cohort caps PDZ3-bridged DLG4 and NR2B.

Irie et al. 1997 (PMID 9278515, Science 277:1511; yeast two-hybrid,
recombinant binding and brain co-precipitation): the neuroligin
C-terminal tail binds the third PDZ domain of PSD-95, while NMDA2
subunits use PDZ1 and PDZ2, so one PSD-95 can hold both. GO:0030165
IDA (PMID 17474715) records the PDZ binding of this entry.

Optional postsynaptic cohort, empty in the default cell. This is the
cell's own NLGN1. The apposed_nlgn1_sites of l02_nrxn2 belong to an
opposing cell and are not reused. Neurexin contact and clustering are
outside this module and are not required for the tail contact.

One NLGN1 tail per DLG4. Pair plus bridge can never exceed the NLGN1
supplied, so at excess DLG4 the cohort sets how much scaffold and
receptor are bridged. Each pair removes one mobile DLG4 from the pool
shared with l12_scribble and the other DLG4 users. PDZ1/2 stay open:
the pair still captures unbound surface NR2B, and NLGN1 can join DLG4
that already retains NR2B (l08_dlg4). Either order gives one bridge
state. Bridged NR2B is outside the l08_dlg4 uptake flow until released.

Compare NR2B uptake and free DLG4 at equal NR2B arrival and DLG4 across
NLGN1 supply. Illustrative and untested. No synapse function inferred.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, move, parameter,
    reads_amount, spend,
)
from runs.contributions.l08_dlg4 import dlg4, retained, surface
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Pdz3Bridge(Component):
    source = (
        "Q8N2Q7, PMID 9278515. No affinity is converted from the "
        "binding assays. Borrowed: l08_dlg4 NR2B association 1/(U T) "
        "and release 0.25/T for the PDZ1/2 contact in either context. "
        "Assumed: the same 1/(U T) encounter for the PDZ3 tail contact "
        "with a shorter 2 T residence, and no cooperativity between "
        "the two contacts, so the binding square closes."
    )
    tail: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    anchored: Stock = reads_amount(U)
    bridge: Stock = reads_amount(U)
    tail_on = parameter(1 / (U * T), nonnegative=True)
    tail_off = parameter(0.5 / T, nonnegative=True)
    receptor_on = parameter(1 / (U * T), nonnegative=True)
    receptor_off = parameter(0.25 / T, nonnegative=True)
    dock = cycle(rate=tail_on * tail * scaffold,
                 per_cycle=[move(1, tail, pair), spend(1, scaffold)], publish_extent=True)
    undock = cycle(rate=tail_off * pair,
                   per_cycle=[move(1, pair, tail), form(1, scaffold)])
    load = cycle(rate=receptor_on * pair * receptor,
                 per_cycle=[move(1, pair, bridge), spend(1, receptor)], publish_extent=True)
    unload = cycle(rate=receptor_off * bridge,
                   per_cycle=[move(1, bridge, pair), form(1, receptor)])
    join = cycle(rate=tail_on * tail * anchored,
                 per_cycle=[move(1, anchored, bridge), spend(1, tail)], publish_extent=True)
    split = cycle(rate=tail_off * bridge,
                  per_cycle=[move(1, bridge, anchored), form(1, tail)])


nlgn1, pair, bridge = states = tuple(
    cell.stock(cytosol, name, U) for name in
    ("postsynaptic_surface_nlgn1", "nlgn1_dlg4_pdz3", "nlgn1_dlg4_nr2b")
)
route = Pdz3Bridge(
    tail=nlgn1, scaffold=dlg4, pair=pair, receptor=surface, anchored=retained, bridge=bridge,
).named("l05b_nlgn1_pdz3_bridge")
parts: tuple[Component, ...] = (
    route,
    # No Translation makes NLGN1. The supply lumps synthesis, export and
    # insertion. Zero keeps the cohort conditional on a postsynaptic input.
    synthesis(nlgn1, 0 * U / T, source="Optional postsynaptic NLGN1 supply. Abundance unknown, not zero in neurons."),
    degradation(nlgn1, 0.05 / T, source="Assumed 20 T loss of unbound surface NLGN1, as for l12_nefl sites."),
    Access(pool=nlgn1).named("l05b_nlgn1_access"),
    Access(pool=pair).named("l05b_nlgn1_dlg4_access"),
    Access(pool=bridge).named("l05b_nlgn1_bridge_access"),
)
# Bound NLGN1 is protected from loss until it returns to the free form.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
