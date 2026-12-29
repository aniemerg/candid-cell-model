"""The proteasome trims tagged GLI3 to its repressor and frees SUFU.

Reactome R-HSA-5610754 (release 99, BlackBoxEvent): the 26S
proteasome processes 4xUb-p13S-GLI3:SUFU to GLI3R and SUFU, both
cytosolic. The repressor is about 83 kDa and lacks the C-terminal
activation domain. PMID 21921029 (cultured cells and purified
proteasomes): partial processing needs the folded zinc-finger
domain, an adjacent linker and the C-terminal degron. PMID 10693759
(mouse and chick limb, cultured cells): processed Gli3 is a
repressor. No rate is reported.

Continue from the tagged stock of l09_btrc_gli3. It takes a shared
cytosolic proteasome slot. Completion returns the slot, one SUFU to
the pool that retains GLI1 and GLI3, one GLI3R, and the C-terminal
part as peptide equivalents carrying the thirteen phosphates and
four packages. One repressor per engaged chain is assumed. Complete
degradation of a fraction is not resolved.

The repressor then needs a reader, or this step changes nothing
downstream. Add the smallest one: net nuclear entry, and reversible
occupancy of the GLI1 promoter of l01_gli3 in a silent state, as
ACTRT1 does in l01_actrt1. That the GLI1 promoter is a GLI3R target
follows PMID 10075717 as recalled, an assumption here.

No reuse route is known for the tagged chain, so the competition is
for proteasome slots with all other cytosolic cargo, and at the
promoter, where a site held by the repressor is closed to the
GLI3:CBP activator. A promoter site held is returned intact on
release. Silent without the PKA, CK1, GSK3 and beta-TrCP chain.

Compare GLI1 message at equal activator across cAMP inputs, and free
slots and SUFU. Count GLI3 as full length up to the busy stock, then
as repressor plus C-terminal equivalents. Implemented without
execution.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions.l01_gli3 import GliPromoter, site
from runs.contributions.l07_gli1_sufu import sufu
from runs.contributions.l09_btrc_gli3 import tagged
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_turnover import free
from runs.expression_inventory import cytosol
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class Gli3Delivery(Delivery):
    source = (
        "Assumed. Borrow the shared 0.5/(U T) encounter between "
        "tagged cargo and free cytosolic proteasome slots."
    )


class PartialProcessing(Component):
    source = (
        "R-HSA-5610754, PMID 21921029. Assumed 0.75/T completion, the "
        "l09_turnover value for full degradation, with unit yield of "
        "repressor. Unfolding cofactors and ATP are pooled in it."
    )
    busy: Stock = reads_amount(U)
    slots: Stock = reads_amount(U)
    repressor: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    fragments: Stock = reads_amount(U)
    completion = parameter(0.75 / T, nonnegative=True)
    trim = cycle(rate=completion * busy,
                 per_cycle=[spend(1, busy), form(1, slots), form(1, repressor),
                            form(1, partner), form(1, fragments)], publish_extent=True)


class RepressorEntry(Component):
    source = "Assumed 1 T net nuclear entry with transport factors buffered. No return over a pulse."
    outside: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    transit = parameter(1 / T, nonnegative=True)
    enter = flow(source=outside, target=inside, rate=transit * outside, publish_total=True)


class RepressorOccupancy(GliPromoter):
    source = (
        "PMID 10693759 for repressor function. Assumed one silent "
        "footprint per promoter, with the activator values of "
        "l01_gli3: 1/(U T) recruitment and 2 T residence."
    )


busy, repressor, fragments = (cell.stock(cytosol, name, U) for name in (
    "proteasome_sufu_gli3_p13", "gli3_repressor", "gli3_c_terminal_peptide_equivalents",
))
nuclear = cell.stock(nucleus, "gli3_repressor", U)
silent = cell.stock(nucleus, "gli1_promoter_gli3_repressor", U)
parts: tuple[Component, ...] = (
    Gli3Delivery(extracted=tagged, available=free, occupied=busy).named("l09_deliver_gli3"),
    PartialProcessing(busy=busy, slots=free, repressor=repressor, partner=sufu,
                      fragments=fragments).named("l09_gli3_partial_processing"),
    RepressorEntry(outside=repressor, inside=nuclear).named("l09_gli3_repressor_entry"),
    RepressorOccupancy(activator=nuclear, site=site, occupied=silent).named("l09_gli3_repressor_on_gli1"),
    # GLI1 promoter occupancy here and the RUNX2 complex of
    # l07_runx2_gli3r both draw the nuclear repressor, so its one
    # sharing policy sits here with the owner of the stock.
    Access(pool=nuclear).named("gli3_repressor_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (busy, repressor, fragments, nuclear, silent)}
