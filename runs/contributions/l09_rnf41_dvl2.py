"""VANGL-associated RNF41 K63-tags the DVL2 DEP domain and keeps it off Frizzled.

Reactome R-HSA-9999511 (release 99, Reaction, plasma membrane): RNF41
(NRDP1), held in the core PCP complex through VANGL, K63
polyubiquitinates DVL. PMID 28481871 (glioblastoma cell lines with
restored Nrdp1): Nrdp1 binds VANGL1 and VANGL2 and K63-polyubiquitinates
the DVL DEP domain. The mark hinders DEP binding to phosphatidic acid
and Wnt-responsive recruitment of DVL to FZD. It does not lower DVL2
protein, so no proteasomal route is added. No rate constant is
reported. Transfer the mechanism, not the tumor context.

The cell has no VANGL or RNF41 pool. Declare one optional pool of
RNF41 already associated with VANGL at the membrane. Its fixed form
absorbs VANGL binding (R-HSA-9999405) and RNF41 self-turnover. It
starts empty with no supply, so the route is silent by default.
Select DVL2 (O14641) from the event's DVL alternatives because its
free pool exists. Niu et al. hepatocyte total of 1.14e4 copies per
cell (PMID 35579278) is not mapped to U.

The E2 is not identified in the event. Assume the K63-specific
UBE2N:UBE2V1 pair of l09_ube2v1 and a minimal chain of two. Tagged
DVL2 is outside the pool that FZD6 in l09_fzd6, PIP5K1B in l06_dvl2
and KLHL12 draw on. Reuse is by soluble CYLD of l09_spata2: PMID
20227366 shows CYLD removes K63 chains from DVL. Its action on the
DEP-domain chains is assumed.

Compare, at equal FZD6 and WNT input, FZD6:DVL2 and PIP5K1B pairing as
RNF41 and CYLD vary. Implemented without execution. Illustrative,
not a prediction.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l06_dvl2 import free as dvl2
from runs.contributions.l09_spata2 import enzyme as cyld
from runs.contributions.l09_turnover import Access
from runs.contributions.l09_uba6 import ubiquitin
from runs.contributions.l09_ube2v1 import charged, idle
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class NrdpDishevelled(Component):
    source = (
        "R-HSA-9999511, PMID 28481871. Assumed, replaceable values "
        "on the scale of the other RING ligase contacts: 1 T "
        "docking at unit RNF41, 2 T escape returning both partners "
        "intact, and transfer at 1/(U T) limited by the first of "
        "two UBE2N:UBE2V1 discharges. RNF41 is held from docking "
        "and released at transfer. The discharged E2 pair returns "
        "to its idle pool."
    )
    ligase: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    idle: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    docking = parameter(1 / (U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    transfer = parameter(1 / (U * T), nonnegative=True)
    dock = cycle(rate=docking * ligase * client,
                 per_cycle=[move(1, client, held), spend(1, ligase)])
    undock = cycle(rate=escape * held,
                   per_cycle=[move(1, held, client), form(1, ligase)])
    tag = cycle(rate=transfer * held * donor,
                per_cycle=[move(1, held, tagged), move(2, donor, idle), form(1, ligase)],
                publish_extent=True)


class DepChainRemoval(Component):
    source = (
        "PMID 20227366. Borrow the basal 1/(U T) per CYLD dimer of "
        "l09_spata2 with CYLD as a retained catalyst. SPATA2 gain "
        "is not applied to this client. Both ubiquitins return to "
        "the free pool and DVL2 returns to its available pool. "
        "Water buffered."
    )
    enzyme: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    restored: Stock = reads_amount(U)
    ub: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    trim = cycle(rate=activity * enzyme * tagged,
                 per_cycle=[move(1, tagged, restored), form(2, ub)], publish_extent=True)


ligase, held, tagged = states = tuple(cell.stock(cytosol, name, U) for name in (
    "vangl_associated_rnf41", "rnf41_dvl2", "k63_dep_dvl2",
))
parts: tuple[Component, ...] = (
    NrdpDishevelled(ligase=ligase, client=dvl2, held=held, donor=charged, idle=idle,
                    tagged=tagged).named("l09b_rnf41_dvl2"),
    DepChainRemoval(enzyme=cyld, tagged=tagged, restored=dvl2,
                    ub=ubiquitin).named("l09b_cyld_k63_dvl2"),
    Access(pool=ligase).named("l09b_vangl_rnf41_access"),
    synthesis(ligase, 0 * U / T, source="Optional VANGL-associated RNF41 input."),
    degradation(ligase, 0.1 / T, source="Assume 10 T free lifetime, protected while docked."),
)
# Held counts one DVL2 and one RNF41. Tagged counts one DVL2 and two
# ubiquitins. Free DVL2 and the charged E2 pair keep the policies
# already published for them.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
