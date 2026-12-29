"""R-HSA-199206. PDZD11 is in the catalyst group with SLC5A6, so hold it there.

Reactome lists two proteins for the sodium-coupled pantothenate and
lipoate entry: SLC5A6 and PDZD11. l08_smvt builds the transporter, with
two sodium per vitamin and the delivered pantothenate going on to PANK2,
and treats the carrier as a bare apical cohort. l05_pdzd11 builds the
adaptor, but only for what it does at the adherens junction, where
PLEKHA7 recruits it and it docks Tspan33 with ADAM10; it says in its own
words that only that ordinary junctional docking is used. The adaptor's
other listed partner, the multivitamin transporter, was not connected.

What this adds. A reversible association between free PDZD11 and the
apical SLC5A6 cohort, and transport by the bound form at the same
per-unit rate. The adaptor does not change how fast one carrier turns
over here; what it changes is how many carriers are at the surface,
because the bound form carries no loss of its own while the free form
keeps the 0.1/T surface residence l08_smvt borrowed from SGLT1. So
raising PDZD11 raises the standing apical carrier and, through it, the
delivered vitamin, and removing PDZD11 lets the cohort decay. That is
the mechanism as an omission rather than a rate, which is worth saying
plainly: no second loss is declared for either form, l08_smvt stays the
only owner of the free carrier's turnover, and whether the bound form is
genuinely protected or merely slower to be lost is not measured here.

Which free partner becomes limiting. PDZD11, and it is already spoken
for. The same free pool docks on junctional PLEKHA7 in l05_pdzd11 to
hold ADAM10 at the zonula adherens, under the allocation policy declared
there, so in an epithelial context with junctions present the adaptor
has to be divided between holding a protease at the junction and holding
a transporter at the apical surface. Taking it for the transporter
leaves fewer locked ADAM10 units, which the TSPAN14, TSPAN15, Notch
processing and cadherin shedding routes that share the mobile ADAM10
pool of l05_mir449 then see. That is the competition this creates, and
it runs in both directions.

What the delivered cargo does. Nothing changes downstream of the
transporter itself: the bound form moves R-lipoate to the free lipoate
pool and pantothenate to the l06_pank2 pool on the same two-sodium
stoichiometry, so PANK2 phosphorylation and the coenzyme A route see
more substrate, and the Na+/K+-ATPase of l10_nak pays for the sodium as
before. The apical carrier pool had two draws once this binding is added
and no allocation policy, so one is added at its declaration in l08_smvt.

Evidence by kind. Measured, or asserted by the record's references
(PMID 10334869, PMID 21183659, PMID 10329687, PMID 9516450): that
PDZD11 belongs with SLC5A6 in this step. Only that membership is taken
from them; no affinity, no stoichiometry beyond one adaptor per carrier,
and no surface-expression measurement is converted. Borrowed: the
1/(U T) association and 0.5/T release are the unit-encounter and 2 T
residence convention these files use for adaptor contacts, including
l05_pdzd11's own junctional docking; the transport is the
l08_smvt component instantiated unchanged, so every substrate midpoint,
the two sodium occupancy factors and the 1/T turnover carry over.
Assumed: equal per-unit activity for the bound and free forms, one
adaptor per carrier, and protection of the bound form from surface loss.
Unknown, not zero: the hepatocyte abundances in the packet, 4.45e5
copies of PDZD11 and 8.31e5 of SLC5A6 per cell, are not converted to U,
so neither cohort is sized from them, and the apical carrier keeps its
conditional zero start.

Compare apical carrier, bound carrier, delivered pantothenate and locked
ADAM10 at matched sodium as PDZD11 supply varies, including zero, and
again with junctional PLEKHA7 present and absent to show the two demands
on one adaptor. Count the carrier in its free and bound forms and the
adaptor across free, junctional, locked and transporter-bound states.
Implemented, not exercised.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l05_pdzd11 import free as adaptor
from runs.contributions.l06_pank2 import pantothenate
from runs.contributions.l08_smvt import MultivitaminEntry, acid, carrier, lipoate, vitamin
from runs.contributions.l10_nak import sodium_in, sodium_out
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AdaptorHold(Component):
    source = (
        "R-HSA-199206 puts PDZD11 in the catalyst group with SLC5A6. "
        "One adaptor per carrier, reversible, on the 1/(U T) encounter "
        "and 2 T residence these files use for adaptor contacts, "
        "including the junctional docking of l05_pdzd11. No affinity is "
        "converted from the record's references. The bound form carries "
        "no loss of its own, which is how the adaptor raises the "
        "standing surface cohort; l08_smvt keeps the only loss, on the "
        "free form."
    )
    adaptor: Stock = reads_amount(U)
    free_carrier: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    hold = cycle(rate=association * adaptor * free_carrier,
                 per_cycle=[spend(1, adaptor), spend(1, free_carrier), form(1, bound)])
    let_go = cycle(rate=release * bound,
                   per_cycle=[spend(1, bound), form(1, adaptor), form(1, free_carrier)])


class BoundMultivitaminEntry(MultivitaminEntry):
    source = (
        "The l08_smvt entry unchanged on the adaptor-bound carrier: "
        "equal per-unit activity is assumed, since the record gives "
        "PDZD11 no catalytic role and no measurement of a per-carrier "
        "difference is used. The adaptor's effect is on how many "
        "carriers stand at the surface, not on each one's rate."
    )


# One new stock, the adaptor-bound carrier. It starts empty, as the
# apical cohort of l08_smvt does, and is drawn only by the release above.
bound = cell.stock(cytosol, "apical_pdzd11_slc5a6", U)
parts: tuple[Component, ...] = (
    AdaptorHold(adaptor=adaptor, free_carrier=carrier, bound=bound).named("l08b_pdzd11_smvt_hold"),
    BoundMultivitaminEntry(carrier=bound, no=sodium_out, ni=sodium_in, acid=acid,
                           vitamin=vitamin, lipoate=lipoate,
                           product=pantothenate).named("l08b_pdzd11_smvt_entry"),
)
start: dict[Stock, Quantity] = {bound: 0 * U}
