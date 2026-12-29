"""Q66LE6 PPP2R2D (B55 delta). IER5 is the cofactor that points
PP2A:B55 at HSF1, and HSF1 makes IER5.

UniProt Q66LE6: substrate-recognition subunit of PP2A; interacts
with IER5 (PMID 25816751). Cell-cycle roles in the entry are by
similarity only and are left to the ENSA and ARPP19 routes already
on the shared B55 pool. PMID 25816751 (Ishikawa et al., FEBS Lett
2015, human cultured cells): IER5 binds PP2A and its B55 regulatory
subunits, B55 subunits bind HSF1, expression of IER5 with B55
dephosphorylates HSF1 and activates HSF1 target genes, and IER5 is
concluded to be a positive feedback regulator of HSF1.

Cofactor: IER5. Substrate: resting, phosphorylated HSF1 of l09_hsf1.
Product: the released HSF1 that l02_dnajb1 assembles into nuclear
trimers. Consumers: the trimer's promoters, here DNAJB1 (l07_dnajb1)
and the IER5 element added below, which closes the loop. Material:
one free IER5 holds one soluble PP2A:B55 of l04_phax, so IER5 also
withdraws phosphatase from PHAX, AKT, ENSA, ARPP19 and PABIR1. The
holoenzyme is retained through catalysis and one phosphate is
returned per HSF1. With an HSF1 pulse and aggregate input as in
l09_hsf1, compare trimer, DNAJB1 message and the B55 left for PHAX
with the IER5 element set to zero or present. HSF1 is conserved
over resting + released + three per trimer. B55 is conserved over
soluble + IER5-held + its other holds.

Absorbed or unresolved: the pooled soluble PP2A:B55 stock is not
split by B55 isoform, and the abstract says B55 without naming
delta, so the delta assignment rests on the UniProt curation. The
HSF1 sites and the opposing kinases are not named in the abstract:
one representative inhibitory phosphate is counted and no
re-phosphorylation of released HSF1 is added, as on the existing
aggregate route. That HSF1 drives IER5 through a promoter element is
read from the feedback conclusion; the element is assumed. IER5 is
kept in the cytosol with the phosphatase and resting HSF1, absorbing
its nuclear exchange. Rates are borrowed or assumed model scales.
Illustrative, not a prediction.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs import accessibility as ac
from runs.contributions import l02_dnajb1 as reset, transcription as tx, translation as tr
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l04_phax import pp2a
from runs.contributions.l09_hsf1 import factor as resting, released
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


class Ier5Site(PromoterBinding):
    source = (
        "PMID 25816751 feedback conclusion. Element assumed. Borrow "
        "the l07_dnajb1 open-dependent 1/(U T) capture and 2 T "
        "residence for one trimer per footprint."
    )


class Ier5Output(MNTTemplate):
    source = "Assume the MNT completion weight per occupied site, one processed transcript, rapid export."


class TargetedReset(Component):
    source = (
        "PMID 25816751. Assume 1:1 IER5 holding of the soluble "
        "trimer at 1/(U T) with 2 T residence, and HSF1 reset at "
        "1/(U T) by the IER5-held holoenzyme only, the PHAX "
        "unit-input hazard of l10_b55_akt. Free B55 holoenzyme is "
        "given no HSF1 activity, a limiting case. One phosphate per "
        "HSF1. Water buffered."
    )
    cofactor: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    targeted: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    activity = parameter(1 / (U * T), nonnegative=True)
    join = cycle(rate=binding * cofactor * enzyme,
                 per_cycle=[spend(1, cofactor), spend(1, enzyme), form(1, targeted)])
    part = cycle(rate=release * targeted,
                 per_cycle=[spend(1, targeted), form(1, cofactor), form(1, enzyme)])
    reset = cycle(rate=activity * targeted * substrate,
                  per_cycle=[move(1, substrate, product), form(1, pi)], publish_extent=True)


ier5 = cell.stock(cytosol, "free_ier5", U)
targeted = cell.stock(cytosol, "ier5_pp2a_b55", U)
vacant = cell.stock(nucleus, "ier5_hse", U)
occupied = cell.stock(nucleus, "ier5_hsf1_trimer", U)
message = cell.stock(cytosol, "ier5_mrna", U)
inactive = cell.stock(cytosol, "ier5_inactive_message", U)
busy = cell.stock(cytosol, "ier5_ribosomes", U)
parts: tuple[Component, ...] = (
    # reset.trimer keeps its one share policy, in l02_dnajb4.
    Ier5Site(free=reset.trimer, vacant=vacant, bound=occupied,
             opened=ac.opened, closed=ac.closed).named("l05_ier5_hse_binding"),
    Ier5Output(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
               available=occupied, message=message).named("l05_ier5_hsf1_output"),
    tr.MessageDecay(message=message, inactive=inactive).named("l05_ier5_message_decay"),
    tr.Translation(message=message, free=tr.free, engaged=busy,
                   product=ier5).named("l05_translate_ier5"),
    degradation(ier5, 0.5 / T, source=(
        "Assume a 2 T lifetime for free IER5, an immediate early "
        "product. Protected while holding the phosphatase."
    )),
    TargetedReset(cofactor=ier5, enzyme=pp2a, targeted=targeted, substrate=resting,
                  product=released, pi=phosphate_c).named("l05_ier5_b55_hsf1_reset"),
    # Holding and loss both draw on free IER5. Soluble B55 keeps the
    # l09_pabir1 policy; resting HSF1 gets one in l09_hsf1.
    Access(pool=ier5).named("l05_free_ier5_access"),
)
# The element is constitutive at 0.1% of the 1 U background locus
# weight, as for the DNAJB1 element, and inert until a context
# supplies HSF1 trimer. Set it to zero to remove the feedback.
start: dict[Stock, Quantity] = {
    ier5: 0 * U, targeted: 0 * U, vacant: 0.001 * U, occupied: 0 * U,
    message: 0 * U, inactive: 0 * U, busy: 0 * U,
}
