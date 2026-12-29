"""R-HSA-9935299. Follow nuclear RNA with accessible 5' phosphate.

Include shortened DXO products and exposed downstream CPSF3 fragments
(R-HSA-9970193, Eaton et al. 2018). Assume DXO has dissociated before
XRN2 access. No direct protein transfer inferred. Resolve an occupied
enzyme state to compete with ribosomal ITS2 processing and minor PAS
fragment disposal. Only unbound enzyme turns over in l04_nol9. Body
units count digested substrates, not individual mononucleotides. One
RNA in each free, held or digested state. Do not count the NMP already
removed by DXO a second time.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l04_dxo_digest as dxo, l04_fos_cpsf3 as fos, l04_pcf11_pas as pas
from runs.contributions.l04_nol9 import xrn2
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class ProcessiveClearance(Component):
    source = (
        "Q9H0D6. Borrow the 1 T unit encounter used for DXO. "
        "Assume a 2 T enzyme residence like cytosolic XRN1 turnover, "
        "with buffered water, metal and no length resolution."
    )
    free: Stock = reads_amount(U)
    body: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    digested: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    turnover = parameter(0.5 / T, nonnegative=True)
    engage = cycle(rate=capture * free * body,
                   per_cycle=[move(1, body, bound), spend(1, free)])
    digest = cycle(rate=turnover * bound,
                   per_cycle=[move(1, bound, digested), form(1, free)], publish_extent=True)


parts: tuple[Component, ...] = (Access(pool=xrn2).named("free_xrn2_access"),)
start: dict[Stock, Quantity] = {}
for cohort, body in (("denadded", dxo.nad_trimmed), ("gpppa", dxo.cap_trimmed),
                     ("fos_distal", fos.fragment), ("pcf11_pas1", pas.downstream)):
    bound = cell.stock(nucleus, "xrn2_bound_" + cohort, U)
    digested = cell.stock(nucleus, "xrn2_digested_" + cohort, U)
    parts += (ProcessiveClearance(free=xrn2, body=body, bound=bound,
                                  digested=digested).named("xrn2_" + cohort),)
    start.update({bound: 0 * U, digested: 0 * U})
