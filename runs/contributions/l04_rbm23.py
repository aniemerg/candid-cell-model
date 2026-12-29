"""Q86U06, PMID 15694343 and NCBI Gene 55147. Conditional
steroid-responsive cells. Represent RBM23 association at pS2 as
a productive ESR1 state. Assume one CAPER beta per receptor dimer
and exclusive occupancy versus the resolved p300 and PCAF states.
Other coactivators permissive. Use the existing TFF1 site weight
and recovery step. No extra loci or direct U1 dependence inferred.

Compare equal active ESR1 with limiting p300 across RBM23 pulses
for TRIP4-dependent TFF1 processing and ribosome use. Include this
state in site and dimer totals and count free plus bound CAPER beta.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l04_esr1 as locus
from runs.nuclear_inventory import cell, nucleus


class CaperRecruitment(Component):
    source = "Borrow p300 unit encounter and 1 T cofactor residence from the existing pS2 cycle."
    factor: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    reset: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    recruit = cycle(rate=capture * factor * site,
                    per_cycle=[move(1, site, active), spend(1, factor)])
    clear = cycle(rate=release * active,
                  per_cycle=[move(1, active, reset), form(1, factor), form(1, receptor)])


class CaperOutput(locus.TFF1Induction):
    source = "Assume equal productivity per occupied TFF1 site across coactivator routes."


free = cell.stock(nucleus, "available_rbm23", U)
active = cell.stock(nucleus, "tff1_esr1_rbm23", U)
parts: tuple[Component, ...] = (
    CaperRecruitment(factor=free, receptor=locus.esr1, site=locus.bound, active=active, reset=locus.resetting),
    CaperOutput(productive=locus.ac.productive, actb=locus.tx.actb_available,
                aldh2=locus.tx.aldh2_available, available=active, message=locus.rna),
)
start: dict[Stock, Quantity] = {free: 0 * U, active: 0 * U}
