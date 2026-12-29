"""R-HSA-9820895. DIS3L2 takes the uridylated message down the 3' route.

The Reactome reaction has DIS3L2 (Q8IYB7) bind PABPN1 on a uridylated
mRNA during Z-decay, the degradation of maternal messages by zygotic
factors. The PABPN1-coated form is not represented here: this cell's
PABPN1 is nuclear (l04_paxt), while its uridylated message and this
nuclease are cytosolic, and nothing connects the two compartments. What is
implemented is the nuclease arm, whose substrate preference is the better
supported part. PMID 23503588 (Malecki et al. 2013, abstract read,
S. pombe genetics with purified enzyme) shows Dis3L2 loss is synthetically
lethal with xrn1 deletion, that transcripts accumulate and decay slows in
an lsm1 background, that accumulated transcripts are more uridylated, and
that the enzyme prefers uridylated substrates in vitro, defining a 3' to 5'
route alternative to XRN1 and the exosome.

l09_tut_mrna_tail uridylates the short-tailed ALDH2 message with TUT4 and
TUT7 and sends it only one way, into the LSM1-7 ring of l04_aldh2_decap
ahead of DCP1A, DCP2 and XRN1, and its own note says the DIS3L2 route has
no pool here. This adds it.

Which free partner becomes limiting. Free DIS3L2: a captured message holds
one nuclease until digestion finishes, so at a message load above the
nuclease amount the marked pool waits, and the enzyme, not the substrate,
sets the rate. What sees the change is the competing 5' route: every
message the nuclease takes is one the LSM1-7 ring does not, so ring
occupancy, decapping and the m7GDP and body equivalents of l04_dcp2 all
fall while a load lasts, and free rings stay available for the histone
messages that draw on the same pool. The yeast genetics behind this
redundancy is exactly the lsm1 and xrn1 result above.

Released partners and counting. Digestion returns the nuclease and the two
uridines as UMP to the pool the ring route also returns them to, and
leaves the rest of the message as one digested equivalent: the cap and the
twelve A residues are not returned to nucleotide pools, since the shared
ALDH2 chain accounts for them on the 5' route and splitting them here
would double count.

The message needs the TUT route and the nuclease cohort is zero by
default, so the default cell is unchanged. Supply both and compare ring
occupancy, decapping extent and digested equivalents as DIS3L2 varies.
Implemented, not executed.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend,
)
from runs.contributions.l02_dolichol import ump
from runs.contributions.l09_tut_mrna_tail import marked
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class UridylTailDigestion(Component):
    source = (
        "R-HSA-9820895 and PMID 23503588 for the enzyme, its preference for "
        "uridylated substrates and the alternative route; no rate or "
        "affinity for a human message is taken from either. Borrow the "
        "1/(U T) capture of the LSM1-7 ring in l09_tut_mrna_tail, so marked "
        "message is offered to both routes on the same scale and the split "
        "follows their abundances, and assume digestion completes in 1 T "
        "once captured, the ring and decapping scale of this cell. "
        "Processive 3' to 5' digestion is lumped into that one step, so "
        "intermediate lengths are not resolved, and unmarked messages are "
        "assumed not to be captured at all rather than captured weakly."
    )
    enzyme: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    residue: Stock = reads_amount(U)
    digested: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=capture * enzyme * marked,
                 per_cycle=[move(1, marked, held), spend(1, enzyme)], publish_extent=True)
    digest = cycle(rate=turnover * held,
                   per_cycle=[move(1, held, digested), form(1, enzyme), form(2, residue)],
                   publish_extent=True)


enzyme, held, digested = states = tuple(cell.stock(cytosol, key, U) for key in (
    "active_dis3l2", "dis3l2_oligouridylated_aldh2_mrna", "dis3l2_digested_mrna_equivalents",
))
# The marked message keeps its declaration in l09_tut_mrna_tail and the UMP
# pool its owner in l02_dolichol. Only the nuclease and its states are new.
parts: tuple[Component, ...] = (
    UridylTailDigestion(enzyme=enzyme, marked=marked, held=held, residue=ump,
                        digested=digested).named("l09_dis3l2_uridyl_digestion"),
    Access(pool=enzyme).named("l09_dis3l2_access"),
    synthesis(enzyme, 0 * U / T, source="Optional cytosolic nuclease cohort."),
    degradation(enzyme, 0.1 / T, source="Borrow the 10 T free TUT7 lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
