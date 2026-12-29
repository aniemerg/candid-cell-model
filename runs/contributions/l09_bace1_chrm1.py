"""The M1 receptor hands BACE1 to the proteasome and loses signalling time doing it.

CORUM-10720, the BACE1-CHRM1 complex, from PMID 22450048 (Jiang et al. 2012,
Neurosci Lett, cultured cells): the M1 muscarinic acetylcholine receptor
interacts with BACE1 and mediates its proteasomal degradation, and raising or
lowering M1 lowers or raises BACE1 and the amyloid peptide it generates. The
CORUM row carries GO:0010498, proteasomal protein catabolic process, with
that paper as experimental evidence.

l09_bace1 cleaves APP with a mature BACE1 that had only a first-order loss,
and l06_chrm1 delivers the receptor to the surface where an agonist lets PLC
make IP3 and DAG. Join them: one surface receptor holds one BACE1, the pair
hands BACE1 to a free proteasome of l09_turnover, and the receptor comes back
intact. So the receptor is the subunit two uses compete for. While it holds
BACE1 it cannot bind acetylcholine, so a receptor pulse lowers sAPPbeta, C99
and the released intracellular domain but also spends receptor time that
would have produced IP3.

Both cohorts are optional, and the shared endomembrane BACE1 starts at 0.5 U
with the basal loss of l09_bace1, which now stands for the routes needing no
receptor. Compare C99 and IP3 across receptor inputs at equal agonist.
Implemented, not exercised.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l06_chrm1 import surface
from runs.contributions.l09_bace1 import active
from runs.contributions.l09_turnover import Access, Process, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ReceptorMediatedDisposal(Component):
    source = (
        "PMID 22450048 for the contact, the proteasomal fate and the "
        "direction. No rate, stoichiometry or ligase is reported, so "
        "assume one receptor per BACE1 and borrow the l06_chrm1 unit "
        "scales, 1/(U T) binding and 1 T residence, with the l09_erad "
        "0.5/(U T) proteasome encounter. No ubiquitin or ligase is "
        "assigned: the paper shows only that the loss is proteasome "
        "dependent, so the chain is unknown here, not absent, and the "
        "handover is one lumped step. The receptor is counted at the "
        "surface and BACE1 in an acidic endomembrane compartment; where "
        "the two meet is not resolved, and the complex is placed with "
        "the receptor. The amyloid reading of the paper is a disease "
        "context and only the shared APP chemistry is followed."
    )
    receptor: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    paired: Stock = reads_amount(U)
    capacity: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    encounter = parameter(0.5 / (U * T), nonnegative=True)
    hold = cycle(rate=binding * receptor * enzyme,
                 per_cycle=[move(1, enzyme, paired), spend(1, receptor)], publish_extent=True)
    let_go = cycle(rate=off * paired,
                   per_cycle=[move(1, paired, enzyme), form(1, receptor)])
    commit = cycle(rate=encounter * paired * capacity,
                   per_cycle=[spend(1, paired), spend(1, capacity), form(1, occupied),
                              form(1, receptor)], publish_extent=True)


paired, occupied, products = (
    cell.stock(cytosol, name, U) for name in (
        "chrm1_bace1", "proteasome_bace1", "bace1_peptide_equivalents",
    )
)
# BACE1 and the receptor keep their declarations, starting amounts, policies
# and turnover with their owners, l09_bace1 and l06_chrm1.
parts: tuple[Component, ...] = (
    ReceptorMediatedDisposal(receptor=surface, enzyme=active, paired=paired, capacity=free,
                             occupied=occupied).named("l09_chrm1_commits_bace1"),
    Process(bound=occupied, free=free, products=products).named("l09_process_bace1"),
    Access(pool=paired).named("l09_chrm1_bace1_access"),
)
# Each paired unit counts one receptor and one BACE1, and each occupied unit
# one BACE1 with one proteasome slot until it is digested.
start: dict[Stock, Quantity] = {s: 0 * U for s in (paired, occupied, products)}
