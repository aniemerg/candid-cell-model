"""Build the GluN1/GluN2B receptor in the ER from the same GluN1 pool the
GluN2A receptor needs, and hand it to the surface cohort already modelled.

R-HSA-9609778 (Reactome human release 99, in R-HSA-9609736 Assembly and
cell surface presentation of NMDA receptors) is the GRIN1:GRIN2B
di-heterotetramer at the endoplasmic reticulum membrane, GRIN1 Q05586 with
GRIN2B Q13224. This cell had the two ends of that receptor's life and not
its birth. l03_grin1 assembles the GluN2A receptor -- `er_grin1` with
`er_grin2a` into a heterodimer, two heterodimers into a channel, then COPII
export, surface delivery and coagonist gating with calcium entry -- while
the GluN2B receptor appears only after it is already at the surface:
l01_step61 holds the exposed GluN1/2B cohort, l12_grin2b marks it for PKA
facilitated gating and delays CDK5-marked receptors in l08_apba1 distal
cargo. Nothing made it. This change adds the ER assembly and the export
that feeds that surface pool.

Free and assembled participants, at the right membrane. Two GluN1 and two
GluN2B per receptor, built as two heterodimers that then combine, which is
the stoichiometry and the route l03_grin1 already uses for GluN2A. The
structures settle the arrangement rather than the count: PMID 24876489
(Karakas and Furukawa, Science 2014;344:992-7) and PMID 25008524 (Lee et
al., Nature 2014;511:191-7) both resolve a GluN1/GluN2B heterotetramer and
show the alternating 1-2-1-2 subunit arrangement with a dimer-of-dimers
architecture, which is why the heterodimer is the right intermediate to
count and why no GluN1 or GluN2B homomer is allowed here. Each ER channel,
COPII carrier and Golgi state holds two of each subunit; the COPII state
also holds one unit of the shared coat capacity, returned on uncoating.

What recruiting these components changes. GluN1 is obligatory for every
NMDA receptor and it is already shared: the GluN2A assembly of l03_grin1,
the GluN2D assembly of l08_grin2d and this GluN2B assembly all draw on one
`er_grin1` pool, under the single `grin1_pairing_access` policy that
l08_grin2d declares for it, so no second policy is added. At fixed GluN1,
supplying GluN2B therefore builds GluN2B receptors at the expense of
GluN2A receptors, and the two have different downstream machinery in this
cell: the GluN2A channel gates and passes calcium in l03_grin1 and is held
by DLG4 and DLG3 (l01_grin2a_dlg4, l02_dlg3_grin2a), while the GluN2B
receptor goes to the STEP61-exposed cohort where CDK5 delays its delivery
and PKA raises its open probability. That substitution is the subtype
switch PMID 8139656 (Monyer, Burnashev, Laurie, Sakmann and Seeburg,
Nature 1994;368:144-7) measured as a change in heteromeric composition
during development of rat cortex, and the functional distinction between
the subtypes that PMID 1350383 (Monyer et al., Science 1992;256:1217-21)
established. Each carrier also takes one coat slot and one SAR1A from the
shared COPII budget, so receptor assembly competes with every other export
route in the cell.

Quantities. Measured: none of the rates. The two structure papers are
static and the two subunit papers are electrophysiological comparisons
whose values are not transferable to this scale; no abundance or half-life
accompanied this complex. Borrowed, unchanged from l03_grin1 so the two
subtypes assemble on identical terms and the outcome is set by subunit
supply: 0.5/(U T) heterodimer pairing, 0.25/(U T) completion from two
dimers, and the l11_copii Budding and post-Golgi dispatch rates. Assumed:
the 0.2/T loss of unassembled GluN2B, the orphan convention this cell
uses, and that assembly is irreversible, as the GluN2A route also assumes.
Limiting cases: no ER quality control, retention signal or chaperone is
represented, although unassembled NMDA receptor subunits are retained and
degraded in the ER, which is what the orphan loss stands in for; GluN1
splice variants and tri-heteromeric GluN1/GluN2A/GluN2B receptors are not
resolved, so the two subtypes are strictly separate cohorts here; and the
delivered receptor's gating, trafficking control and calcium entry stay
with l01_step61 and l12_grin2b, which own them, so nothing in this file
duplicates a channel current. Implemented without execution on an
illustrative U,T scale; silent until GluN1 and GluN2B are both supplied.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l11_copii as coat
from runs.contributions.l01_step61 import exposed
from runs.contributions.l03_grin1 import one as grin1
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class GluN2BAssembly(Component):
    source = (
        "R-HSA-9609778 with PMID 24876489 and PMID 25008524, both of "
        "which resolve a GluN1/GluN2B heterotetramer with alternating "
        "1-2-1-2 subunits built as a dimer of heterodimers. Two GluN1 "
        "and two GluN2B per receptor, through an obligatory "
        "heterodimer; no homomer is allowed. Borrow the 0.5/(U T) "
        "pairing and 0.25/(U T) completion of the GluN2A route in "
        "l03_grin1 unchanged, so neither subtype is given a kinetic "
        "preference the evidence does not support. Irreversible, as "
        "that route also assumes. ER quality control and chaperones "
        "are absorbed into the orphan loss on the free GluN2B pool."
    )
    first: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    channel: Stock = reads_amount(U)
    binding = parameter(0.5 / (U * T), nonnegative=True)
    completion = parameter(0.25 / (U * T), nonnegative=True)
    pair = cycle(rate=binding * first * second,
                 per_cycle=[spend(1, first), spend(1, second), form(1, dimer)])
    assemble = cycle(rate=completion * dimer * dimer,
                     per_cycle=[spend(2, dimer), form(1, channel)], publish_extent=True)


# One GluN1 and one GluN2B in each heterodimer; two of each in the channel and
# in every state after it. The delivered receptor joins the surface cohort
# l01_step61 owns, where its gating and trafficking control already live.
two, pair, er, loaded, outbound, golgi = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "er_grin2b", "glun12b_pair", "glun12b_er", "glun12b_loaded",
        "glun12b_outbound", "glun12b_golgi",
    )
)
parts: tuple[Component, ...] = (
    # Pairing competes with orphan loss on free GluN2B. GluN1 keeps the single
    # grin1_pairing_access policy declared in l08_grin2d for all three subtypes.
    Access(pool=two).named("l11b_er_grin2b_access"),
    GluN2BAssembly(first=grin1, second=two, dimer=pair,
                   channel=er).named("l11b_glun2b_assembly"),
    coat.Budding(cargo=er, capacity=coat.free, loaded=loaded, outbound=outbound,
                 arrived=golgi).named("l11b_glun2b_export"),
    coat.SurfaceDelivery(arrived=golgi, exposed=exposed).named("l11b_glun2b_delivery"),
    synthesis(two, 0 * U / T, source=(
        "Optional neuronal GluN2B cohort, matching the optional subunit pulses "
        "of l03_grin1. Zero by default: no translation of it exists to reuse "
        "and no abundance accompanied this complex.")),
    degradation(two, 0.2 / T, source=(
        "Assume a 5 T lifetime for unassembled GluN2B, the orphan convention "
        "this cell uses. Unassembled NMDA receptor subunits are retained and "
        "cleared in the ER, which this stands in for without naming a route; "
        "no half-life is available.")),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
