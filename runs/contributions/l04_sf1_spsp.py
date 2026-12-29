"""OPM-Q8TAS1-Q15637, PMID 16420481. UHMK1 acts directly on SF1
S80/S82. PMCID PMC5192697 distinguishes enhanced U2AF65 binding
from weaker RNA binding by phosphorylated SF1 in vitro. For already
RNA-bound U2AF assume RNA engagement limits completion and halve
capture as a sensitivity case. The net sign in cells is uncertain.

Compare 0 and 1 U UHMK1 at matched precursor inputs for committed U2
and DDX46 use. Count one SF1 in each ordinary and modified E complex,
one U2AF in each, and two phosphates per modified SF1 including free.
No phosphatase return over this pulse. Reuse existing UHMK1 turnover.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l04_early_commitment as early, l08_uhmk1 as kinase
from runs.nuclear_inventory import cell, nucleus


class SpspModification(Component):
    source = "Borrow p27 unit encounter rate. Lump rapid second transfer into the first encounter."
    enzyme: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    mark = cycle(rate=kinase.route.transfer * enzyme * free * atp,
                 per_cycle=[move(1, free, marked), move(2, atp, adp)], publish_extent=True)


class ModifiedCommitment(Component):
    source = "Match early SF1 capture scale and U2AF handoff except for the relative RNA effect."
    marked: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    recognized: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    joint: Stock = reads_amount(U)
    particle: Stock = reads_amount(U)
    relative = parameter(0.5, nonnegative=True)
    association = parameter(4 / (U * T), nonnegative=True)
    recruitment = parameter(2 / (U * T), nonnegative=True)
    capture = cycle(
        rate=relative * association * marked * recognized * occupied / (occupied + 0.1 * U),
        per_cycle=[spend(1, marked), move(1, recognized, bound)],
    )
    advance = cycle(
        rate=recruitment * bound * (2 * U) * particle / (particle + 1 * U),
        per_cycle=[move(1, bound, joint), form(1, marked)],
        publish_extent=True,
    )


marked = cell.stock(nucleus, "sf1_ps80_ps82", U)
actb = cell.stock(nucleus, "actb_u2af_phospho_sf1", U)
aldh2 = cell.stock(nucleus, "aldh2_u2af_phospho_sf1", U)
parts: tuple[Component, ...] = (
    SpspModification(enzyme=kinase.enzyme, free=early.sf1, marked=marked,
                     atp=kinase.atp_c, adp=kinase.adp_c),
    early.af.FactorAccess(available=marked).named("phospho_sf1_access"),
    ModifiedCommitment(particle=early.af.free_u2, marked=marked, occupied=early.u1.actb_u1, recognized=early.actb_initial,
                       bound=actb, joint=early.af.actb_u2af).named("actb_psf1"),
    ModifiedCommitment(particle=early.af.free_u2, marked=marked, occupied=early.u1.aldh2_u1, recognized=early.aldh2_initial,
                       bound=aldh2, joint=early.af.aldh2_u2af).named("aldh2_psf1"),
)
start: dict[Stock, Quantity] = {marked: 0 * U, actb: 0 * U, aldh2: 0 * U}
