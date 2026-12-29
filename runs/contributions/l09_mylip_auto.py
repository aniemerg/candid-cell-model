"""IDOL ubiquitinates itself with the same UBE2D that tags the LDL receptor.

Q9Y2X8 and its family, PMID 21685362 (Zhang et al. 2011, Genes Dev; cell-free
reconstitution, NMR mapping and a 2.1 A crystal structure of the IDOL RING
with UBE2D1): UBE2D1 to UBE2D4 are the E2 partners of IDOL and support both
IDOL autoubiquitination and IDOL-dependent ubiquitination of the LDLR, the
interface selects UBE2Ds over other E2 enzymes, and mutations that block IDOL
dimerization or the IDOL-UBE2D contact stop LDLR ubiquitination and
degradation. The GO row gives ubiquitin conjugating enzyme activity for
UBE2D4 from that study.

l01_mylip already tags surface LDLR with charged UBE2D from l09_uba1 and gives
the active enzyme only a first-order loss. Add the second reaction of the same
paper: the enzyme takes a ubiquitin from that charged pool onto itself and the
tagged form goes to the proteasome of l09_turnover. So raising IDOL now also
spends it, charged UBE2D is split between the receptor and the ligase, and the
proteasome gains one more client. Less active IDOL leaves more surface LDLR
for lipoprotein uptake and for PCSK9.

The paper used all four UBE2D members. This cell keeps a nuclear UBE2D4 pool
in l09_ube2d4 and a cytosolic charged UBE2D pool in l09_uba1; the cytosolic
one is used here, as l01_mylip does, and stands for the family. IDOL is a
dimer in the structure, which this one-unit enzyme equivalent does not
resolve. MYLIP starts at zero, so the default cell is unchanged. Compare
surface LDLR and endosomal commitment across IDOL inputs with the self-tagging
rate on and off. Implemented, not exercised.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l01_mylip import active
from runs.contributions.l08_pex5l_tag import e2
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_turnover import Access, Process, free
from runs.contributions.l09_uba1 import charged
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Autoubiquitination(Component):
    source = (
        "PMID 21685362 for the reaction and the E2 choice. No rate, site or "
        "chain length is reported. Borrow the 1/(U² T) transfer that "
        "l01_mylip uses for the receptor, so at unit enzyme and donor both "
        "reactions run at the same scale, which the shared interface makes "
        "plausible but which was not measured. One charged UBE2D stands for "
        "the whole chain and leaves as the free enzyme. Whether a dimer "
        "tags itself in cis or in trans is not resolved, and the proteasomal "
        "fate follows the general pattern of this cell, since the paper "
        "measured the modification and not the route of loss."
    )
    enzyme: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    self_tag = cycle(rate=activity * enzyme * enzyme * donor,
                     per_cycle=[move(1, enzyme, tagged), move(1, donor, spent)],
                     publish_extent=True)


tagged, busy, products = (
    cell.stock(cytosol, name, U) for name in (
        "surface_mylip_ub", "proteasome_mylip", "mylip_peptide_equivalents",
    )
)
# MYLIP, the charged E2 and the proteasome keep their declarations, starting
# amounts, policies and other losses with their owners.
parts: tuple[Component, ...] = (
    Autoubiquitination(enzyme=active, donor=charged, spent=e2,
                       tagged=tagged).named("l09_mylip_self_tagging"),
    Delivery(extracted=tagged, available=free, occupied=busy).named("l09_deliver_mylip"),
    Process(bound=busy, free=free, products=products).named("l09_process_mylip"),
    Access(pool=tagged).named("l09_surface_mylip_ub_access"),
)
# Each tagged or proteasome-bound unit counts one MYLIP with its ubiquitin.
# The square in the rate counts one enzyme as substrate and one as catalyst.
start: dict[Stock, Quantity] = {s: 0 * U for s in (tagged, busy, products)}
