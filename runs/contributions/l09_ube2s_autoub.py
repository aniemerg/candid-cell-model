"""UniProt Q16763 PTM. Charged UBE2S on APC/C-FZR1 tags free UBE2S for loss.

UniProtKB 2026_04 records ubiquitination on UBE2S and cites PMID 19822757
(Williamson et al. 2009, PNAS, abstract read), which identifies UBE2C and
UBE2S as the physiological E2 module of the human anaphase-promoting
complex and reports that UBE2S is itself a substrate of APC/C-dependent
ubiquitination. The modified form is the one that is lost: ubiquitinated
UBE2S is routed to the proteasome, while the unmodified pool keeps
elongating chains.

How the fate of the modified protein differs from the original pool.
l09_fzr1 declares free UBE2S, its charged form, their sharing policies, the
optional mitotic input and a 0.1/T first-order loss that stands for routes
needing no ligase. Nothing turned charged E2 against its own pool. Here the
assembled APC/C-FZR1 of l09_fzr1 uses one charged UBE2S as donor on a free
UBE2S as acceptor: the acceptor leaves the free pool as `ub_ube2s`, the
discharged donor returns to the free pool in the same cycle, and the ligase
is retained, so the protein is conserved across the states and only the
ubiquitin moves. One in and one out means the charged pool carries the cost
of each transfer and the free pool falls only as l09_fzr1 recharges it,
which is exactly where this route takes the E2 from chain elongation. The
tagged form then takes a slot in the same finite cytosolic proteasome as
every other client and leaves as peptide equivalents, so it is no longer
counted as UBE2S material. Routing it through the shared service is the
point: during an APC/C pulse these slots come out of the pool that l09_erad,
l09_axin1, l09_prickle1_proteasome and the ACTB cohort of l09_turnover also
draw on, through the proportional grant published there, and the slot is
reused on completion.

Which existing function depends on its availability. Free UBE2S is the E2
that l09_fzr1 and l09_ccnb1 recharge for every K11 extension on late cyclin
B, three transfers per chain through APC11. Losing free UBE2S to this route
slows those extensions at unchanged APC/C and cyclin, which is the
self-limiting arm of the module the paper describes. Only the elongating E2
is affected: UBE2C initiation is untouched, as the evidence names UBE2S.

Measured, borrowed and assumed. Borrowed: 1/(U² T) for the ternary transfer,
the scale used for charged-E2 transfer steps in l09_fzr1 and for package
transfer in l09_axin1; the 0.5/(U T) proteasome encounter of l09_erad; and
the 0.75/T completion of l09_turnover. Assumed and replaceable: one pooled
ubiquitin standing for the degradative chain, with no linkage, length or
acceptor lysine resolved; no requirement that the acceptor be charged or
docked; no deubiquitinase rescue, so degradation here has no competing reuse
arm beyond the free pool's own recharging; and that the tagged form does not
elongate chains. No rate constant for this reaction is reported in the
entry or the cited paper.

Free UBE2S starts at 0.25 U in l09_fzr1 and the assembled ligase at zero, so
nothing happens here until an APC/C-FZR1 pulse, and the default cell is
unchanged. Compare free UBE2S, tagged UBE2S, peptide equivalents, the K11
chain stages on late cyclin B and the slots left for the other clients
across an APC/C pulse. Implemented, not executed. Illustrative, not a
prediction.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_fzr1 import active, charged_s, ube2s
from runs.contributions.l09_turnover import Process, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Autoubiquitination(Component):
    source = (
        "PMID 19822757 for APC/C-dependent ubiquitination of UBE2S. Borrow "
        "the 1/(U² T) ternary transfer scale of l09_fzr1 and l09_axin1. One "
        "pooled ubiquitin per acceptor; the donor is discharged and the "
        "ligase retained, conserving both proteins. Bookkeeping: the "
        "acceptor leaves the free pool and the discharged donor returns to "
        "it in the same cycle, one out and one in, so the free pool is "
        "unchanged per transfer and the charged pool carries the cost. Free "
        "UBE2S falls only as the E2Exchange of l09_fzr1 recharges, which is "
        "where this route competes with chain elongation."
    )
    ligase: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    mark = cycle(rate=transfer * ligase * donor * acceptor,
                 per_cycle=[spend(1, donor), form(1, tagged)],
                 publish_extent=True)


class TaggedDelivery(Delivery):
    source = (
        "Borrow the l09_erad encounter coefficient, 0.5/(U T). Assume the "
        "tagged E2 needs no extraction step."
    )


class TaggedProcessing(Process):
    source = (
        "Borrow the l09_turnover completion rate, 0.75/T, and its reuse of "
        "the slot. Peptides are counted in UBE2S equivalents."
    )


# Free UBE2S, its charged form and the ligase keep their declarations, starts
# and policies in l09_fzr1; the slot pool keeps its own in l09_turnover.
tagged, occupied, products = (cell.stock(cytosol, name, U) for name in (
    "ub_ube2s", "proteasome_ube2s", "ube2s_peptide_equivalents"))
parts: tuple[Component, ...] = (
    Autoubiquitination(ligase=active, donor=charged_s, acceptor=ube2s,
                       tagged=tagged).named("l09b_ube2s_autoub"),
    TaggedDelivery(extracted=tagged, available=free,
                   occupied=occupied).named("l09b_deliver_ube2s"),
    TaggedProcessing(bound=occupied, free=free,
                     products=products).named("l09b_process_ube2s"),
)
start: dict[Stock, Quantity] = {tagged: 0 * U, occupied: 0 * U, products: 0 * U}
