"""Connect an inducible brown adipocyte program to the shared gradient.

Q9HAK2 GO:0001228 is inferred. Reactome R-HSA-9844366 summarizes
mouse EBF2 binding at Ucp1 regulatory DNA. Transfer that direction to
an optional human cohort with permissive cofactors. Reuse the 0.01 U
background Pol II weight and 1 T exchange scale of l04_tead1. As in
l04_pax8, lump translation and arrival into 1/T per active template.
No inducible protein or active EBF2 pulse is supplied in the default.

Fedorenko et al., Cell 2012 (PII S0092867412011130), brown fat inner
membrane currents, support fatty-acid-dependent proton transport. Assume
permissive fatty acids and fixed nucleotide inhibition. Borrow only the
linear drive approximation of l08_slc4a11. At unit UCP1 choose a
synthetic 0.24/T draw per gradient unit comparable to initial synthase
capacity. The matrix label includes inner membrane. Track dissipation
in proton equivalents, without a temperature or long-term energy model.
"""
from cellmodel import Component, Quantity, Stock, T, U, external, flow, parameter, reads_amount
from runs import accessibility as ac
from runs.contributions import l04_mnt as mnt, l04_pax8 as pax, l04_tead1 as sites
from runs.contributions import l10_respiration as energy, transcription as tx, translation as tr
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol, matrix
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class Ebf2Occupancy(sites.TeadOccupancy):
    source = "Q9HAK2. Treat one committed EBF2 unit as occupying one UCP1 enhancer."


class Ucp1Template(mnt.MNTTemplate):
    source = "R-HSA-9844366. Restrict inducible expression to EBF2-bound regulatory units."


class Ucp1Supply(pax.NisSupply):
    source = "Effective arrival and insertion of UCP1 at the inner membrane."


class ThermogenicLeak(Component):
    source = "Fedorenko et al. Assume a fixed permissive fraction for this comparison."
    active: Stock = reads_amount(U)
    drive: Stock = reads_amount(U)
    conductance = parameter(0.24 / (U * T), nonnegative=True)
    dissipate = flow(
        source=drive, target=external("ucp1_dissipation"),
        rate=conductance * active * drive, publish_total=True,
    )


factor = cell.stock(nucleus, "competent_ebf2", U)
site = cell.stock(nucleus, "ucp1_enhancer", U)
occupied = cell.stock(nucleus, "ebf2_ucp1", U)
message = cell.stock(cytosol, "ucp1_mrna", U)
inactive = cell.stock(cytosol, "inactive_ucp1_mrna", U)
active = cell.stock(matrix, "active_inner_membrane_ucp1", U)
occupancy = Ebf2Occupancy(factor=factor, site=site, occupied=occupied)
template = Ucp1Template(
    productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
    available=occupied, message=message,
)
decay = tr.MessageDecay(message=message, inactive=inactive).named("ucp1_decay")
supply = synthesis(active, 0 * U / T, source="Only the induced UCP1 cohort is followed.")
delivery = Ucp1Supply(message=message, delivery=supply.produce)
loss = degradation(active, 0.1 / T, source="Assume a 10 T lifetime as in l08_slc4a11.")
leak = ThermogenicLeak(active=active, drive=energy.gradient)
# Free EBF2 and the vacant enhancer are also drawn by the Blnc1 ribonucleoprotein
# in l07_ebf2_blnc1, so each has its one policy here.
parts: tuple[Component, ...] = (
    occupancy, template, decay, supply, delivery, loss, leak,
    Access(pool=factor).named("competent_ebf2_access"),
    Access(pool=site).named("ucp1_enhancer_access"),
)
start: dict[Stock, Quantity] = {
    factor: 0 * U, site: 0.01 * U, occupied: 0 * U, message: 0 * U, inactive: 0 * U, active: 0 * U,
}
