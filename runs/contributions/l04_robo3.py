"""Reactome R-HSA-9014587, PMID 23746841. Mouse commissural
neuron model extrapolated to a conditional human cohort. ROBO3.2
retains the intron between exons 26 and 27. Compare the retained
fraction at fixed optional promoter weight (e.g. 0.001 U of other
Pol II loci as for FOS) for EJC use and MSI1 sequestration.
Assume a mixed population permissive for both translation routes,
without resolving the timing of midline crossing. One product per
completed precursor. Count each TAP pair until cytosolic arrival.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs import accessibility as ac
from runs.contributions import l04_adar2 as export, l04_mnt as mnt, transcription as tx
from runs.contributions import l06_robo31 as first, l06_robo32 as second
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class RoboChoice(Component):
    source = "Assume neutral partition and 1 T processing as for FGFR2. Buffer other splice events."
    precursor: Stock = reads_amount(U)
    removed: Stock = reads_amount(U)
    retained: Stock = reads_amount(U)
    fraction = parameter(0.5, within=(0, 1))
    rate_constant = parameter(1 / T, nonnegative=True)
    excise = flow(source=precursor, target=removed, rate=rate_constant * (1 - fraction) * precursor)
    retain = flow(source=precursor, target=retained, rate=rate_constant * fraction * precursor)


states = tuple(cell.stock(nucleus, "robo3_" + key, U) for key in
               ("promoter", "precursor", "spliced", "retained", "tap_1", "tap_2"))
promoter, precursor, removed, retained, loaded1, loaded2 = states
parts: tuple[Component, ...] = (
    mnt.MNTTemplate(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                    available=promoter, message=precursor).named("robo3_output"),
    Access(pool=precursor).named("robo3_choice_access"),
    RoboChoice(precursor=precursor, removed=removed, retained=retained),
    export.HostDelivery(nuclear=removed, receptor=export.tap.pair,
                        loaded=loaded1, message=first.message).named("robo31_export"),
    export.HostDelivery(nuclear=retained, receptor=export.tap.pair,
                        loaded=loaded2, message=second.message).named("robo32_export"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
