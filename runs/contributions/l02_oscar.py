"""Q8IYS5. OSCAR recruits the FcR gamma adaptor and reads fibrillar
collagen to prime PLCG2.

PMID 21841309 (Barrow 2011, human and mouse preosteoclasts): OSCAR
binds motifs in fibrillar collagens exposed on remodeling bone and
signals as a costimulatory receptor through FcR gamma, raising
osteoclast numbers in culture. PMID 15155468 (Merck 2004, human
monocytes and dendritic cells): OSCAR associates with FcR gamma,
and its engagement mobilizes calcium. Neither abstract gives an
affinity, a stoichiometry or a rate.

Partner recruited. A supplied surface OSCAR cohort (isoform 2)
reversibly pairs with a supplied FcR gamma dimer (FCER1G). The pair
engages processed type I or type III collagen of l01_pcolce2 and
l02_adamts2, read as abundant matrix and not held. Second step: the
engaged pair converts resting PLCG2 to the primed surface PLCG2 of
l10_plcg2 at one ATP each, so PIP2 cleavage to IP3 and DAG follows
collagen exposure, OSCAR and free adaptor. Compare primed PLCG2 and
IP3 at matched collagen as OSCAR and FcR gamma vary.

Assumed: the engaged ITAM pair stands for the SYK-family kinase
activity it recruits, which is not yet a stock, with one phosphate
per primed PLCG2. Primed PLCG2 is removed by its owner's loss and
does not refill the resting cohort. Secreted isoform 1, DAP12 and
receptor uptake are not represented. Extracellular collagen is
indexed under cytosol as in its owners. Supplies are zero by
default. Implemented without execution.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_pcolce2 import collagen
from runs.contributions.l02_adamts2 import third
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_plcg2 import active as primed
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class OscarSignaling(Component):
    source = (
        "PMID 21841309 and 15155468. Assumed scales: 1/(U T) pairing "
        "and collagen contact with 2 T residences, and priming at "
        "1/(U2 T) with ATP. One adaptor dimer per OSCAR. Collagen, the "
        "engaged pair and its kinase activity are read and retained."
    )
    receptor: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    first: Stock = reads_amount(U)
    third: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pairing = parameter(1 / (U * T), nonnegative=True)
    unpairing = parameter(0.5 / T, nonnegative=True)
    contact = parameter(1 / (U * T), nonnegative=True)
    detachment = parameter(0.5 / T, nonnegative=True)
    priming = parameter(1 / (U * U * T), nonnegative=True)
    join = cycle(rate=pairing * receptor * adaptor,
                 per_cycle=[spend(1, receptor), spend(1, adaptor), form(1, pair)])
    part = cycle(rate=unpairing * pair,
                 per_cycle=[spend(1, pair), form(1, receptor), form(1, adaptor)])
    engage = cycle(rate=contact * pair * (first + third),
                   per_cycle=[move(1, pair, engaged)], publish_extent=True)
    detach = cycle(rate=detachment * engaged, per_cycle=[move(1, engaged, pair)])
    prime = cycle(rate=priming * engaged * resting * atp,
                  per_cycle=[move(1, resting, primed), move(1, atp, adp)], publish_extent=True)


oscar, adaptor, pair, engaged, resting = states = tuple(cell.stock(cytosol, name, U) for name in (
    "surface_oscar", "free_fcer1g_dimer", "oscar_fcer1g", "collagen_engaged_oscar_fcer1g",
    "resting_plcg2",
))
parts: tuple[Component, ...] = (
    *(part for stock, label in ((oscar, "surface OSCAR"), (adaptor, "FcR gamma dimer"),
                                (resting, "resting PLCG2")) for part in (
        synthesis(stock, 0 * U / T, source="Optional myeloid " + label + " cohort."),
        degradation(stock, 0.1 / T, source="Assume a 10 T lifetime, as for primed PLCG2."),
    )),
    *(Access(pool=s).named("l02b_" + label + "_access") for s, label in (
        (oscar, "surface_oscar"), (adaptor, "free_fcer1g"), (pair, "oscar_fcer1g"),
        (resting, "resting_plcg2"),
    )),
    OscarSignaling(receptor=oscar, adaptor=adaptor, pair=pair, first=collagen, third=third,
                   engaged=engaged, resting=resting, primed=primed, atp=atp_c,
                   adp=adp_c).named("l02b_oscar_collagen_signaling"),
)
# Pair and engaged each count one OSCAR and one adaptor dimer.
# Resting plus primed PLCG2 is conserved apart from their losses.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
