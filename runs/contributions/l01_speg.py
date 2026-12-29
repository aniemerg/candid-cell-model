"""Partition existing SERCA2a between basal and SPEG-marked activity.

At matched kinase compare equal turnover and enhanced turnover on
the marked fraction. Sum both uptake extents for stored Ca divided by
two, before other routes. Include one extra ATP per phosphorylation
and one retained phosphate per modified pump until turnover.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, proportional, reads_amount, share
from runs.contributions.l01_cardiac import calcium
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l10_serca import CalciumRecovery, monomer, serca, stored
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class PumpModification(Component):
    source = (
        "Q15772. PMID 30566039, cardiac SPEG second kinase domain "
        "phosphorylates SERCA2a Thr484 and enhances uptake. Select "
        "SR-associated kinase, omit the nuclear isoform. Assume a "
        "1 T phosphorylation time at unit ATP and kinase and 2/T "
        "shared access with pump loss. Buffer Mg and protons."
    )
    kinase: Stock = reads_amount(U)
    pump: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(pump, capacity=ceiling * pump, grant=proportional)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    modify = cycle(rate=activity * kinase * pump * atp,
                   per_cycle=[move(1, pump, product), move(1, atp, adp)], publish_extent=True)


class ModifiedRecovery(CalciumRecovery):
    source = (
        "Borrow SERCA2a coupling and PLN sensitivity. Pool oligomerization "
        "into an illustrative 1.5-fold turnover gain. No fitted rate."
    )


kinase = cell.stock(cytosol, "sr_active_speg", U)
marked = cell.stock(cytosol, "sr_serca2a_pthr484", U)
route = PumpModification(kinase=kinase, pump=serca, product=marked, atp=atp_c, adp=adp_c)
recovery = ModifiedRecovery(active=marked, inhibitor=monomer, free=calcium, stored=stored,
                            atp=atp_c, adp=adp_c, pi=phosphate_c, turnover=0.6 / (U * T))
parts: tuple[Component, ...] = (
    route, recovery,
    synthesis(kinase, 0 * U / T, source="Optional cardiac kinase cohort."),
    degradation(kinase, 0.05 / T, source="Borrow DMPK residence time."),
    degradation(marked, 0.02 / T, source="Match the existing unmarked pump lifetime."),
)
start: dict[Stock, Quantity] = {kinase: 0 * U, marked: 0 * U}
