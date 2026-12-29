"""Q7L1V2. Free MON1B and a shared CCZ1-RMC1 pair limit the RAB7 exchange complex.

GO:0035658, PMID 29038162 (human cells): C18orf8/RMC1 is a subunit
of the CCZ1-MON1 complex, a RAB7 exchange factor, and supports RAB7
recruitment to late endosomes and autophagosomes. Complex Portal
CPX-8166 (MON1B, CCZ1B, RMC1) and CPX-8153 (MON1A, CCZ1, RMC1) share
the partner pair, with subunit counts unresolved. The other queue
reference, PMID 21509660, concerns a different protein and is not
used.

l08_mcc holds the active MON1B trimer with a lumped supply, and
l11_mon1a a preassembled soluble MON1A trimer. Here one free MON1B
joins one CCZ1-RMC1 pair to give one l08_mcc.mcc unit, with membrane
recruitment absorbed as that owner does. A free MON1A can take a
pair from the same pool and feeds the l11_mon1a soluble trimer.
RAB7A-GDP to GTP conversion and early to late endosome maturation
then follow from existing code. Compare RAB7A-GTP, maturation and
the MON1A route across MON1B supply at fixed pair. For a strictly
subunit-limited case set the l08_mcc effective supply to zero. That
rate stands for subunits made and assembled outside this route.

Assumed: one of each subunit per complex, and CCZ1 and CCZ1B treated
as one pool since the paralogs are not distinguished by the cited
work. Each unit made here counts one MON1 paralog and one pair, and
the owners' losses retire all of it. Implemented without execution,
illustrative U,T scale.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l08_mcc as late
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_mon1a import free as mon1a_trimer
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MonIncorporation(Component):
    source = (
        "PMID 29038162 and CPX-8166 give membership, no rate. "
        "Assumed: 1/(U T) encounter and stable incorporation. "
        "Release is left out so the default trimer cohorts do not "
        "shed subunits."
    )
    subunit: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    complete: Stock = reads_amount(U)
    joining = parameter(1 / (U * T), nonnegative=True)
    join = cycle(rate=joining * subunit * partner,
                 per_cycle=[spend(1, subunit), spend(1, partner), form(1, complete)],
                 publish_extent=True)


mon1b, mon1a, pair = states = tuple(cell.stock(cytosol, name, U) for name in (
    "free_mon1b", "free_mon1a", "free_ccz1_rmc1_pair"))
parts: tuple[Component, ...] = (
    MonIncorporation(subunit=mon1b, partner=pair, complete=late.mcc).named(
        "l08b_mon1b_incorporation"),
    MonIncorporation(subunit=mon1a, partner=pair, complete=mon1a_trimer).named(
        "l08b_mon1a_incorporation"),
    # Both paralogs and loss draw on the pair. Each free subunit is
    # drawn by its own joining and loss.
    *(component for pool, label in ((mon1b, "mon1b"), (mon1a, "mon1a"), (pair, "ccz1_rmc1"))
      for component in (
          Access(pool=pool).named("l08b_free_" + label + "_access"),
          synthesis(pool, 0 * U / T, source="Optional supply, no message modeled."),
          degradation(pool, 0.1 / T, source="Borrow the 10 T lifetime of the MON1B trimer."),
      )),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
