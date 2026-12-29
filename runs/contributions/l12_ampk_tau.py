"""R-HSA-9619542. PMID 21204788 supports direct AMPK transfer
to tau Ser262 and altered microtubule binding. Use neuronal free
4R tau and count Ser262 in the single repeat-mark approximation
of l01_tau_calcineurin. Assume marked molecules require reset before
rebinding. MARK1 still acts on lattice-associated substrate.

At matched translation vary alpha2-beta2-gamma1 trimer supply.
Compare MAP7D2 capture and phosphate release via calcineurin.
Each event converts one free tau to one shared marked tau with
one ATP-derived phosphate. Active AMPK is retained.
"""
from cellmodel import Component, Quantity, Stock
from runs.contributions.l05_ampk_eef2k import AMPKInput
from runs.contributions.l05_gamma1 import active, amp, atp_c, adp_c
from runs.contributions.l07_mark1 import tau, marked


class TauRepeatTransfer(AMPKInput):
    source = (
        "Select one accessible AMPK isoform without inferring selectivity. "
        "Borrow gamma1 eEF2K basal 0.4/(U² T), AMP factor up to ten "
        "and 0.5 U offset plus ATP. The kinase argument is the "
        "substrate slot of AMPKInput, here soluble tau."
    )


parts: tuple[Component, ...] = (
    TauRepeatTransfer(trimer=active, kinase=tau, marked=marked,
                      atp=atp_c, adp=adp_c, signal=amp, boost=9),
)
start: dict[Stock, Quantity] = {}
