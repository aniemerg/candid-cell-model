"""CPX-7587 Description (inferred) contradicts direct H2A writing.

Gao et al., PMID 25519132, CK2 kinase assays and P300 recruitment
support suppression of RING1B ligase activity and an activating route.
Assume captured CKIIA2 represents the inhibited state. Leave the
phosphorylation step implicit. H2A output can change through RNF2
and RYBP withdrawal from active ligases. Compare matched PCGF5-AUTS2,
RYBP and CKIIA2 pulses with and without assembly at fixed free RNF2.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l07_auts2 as a
from runs.contributions.l07_ck2a2 import ck2a2
from runs.contributions.l07_pcgf5 import pcgf5
from runs.contributions.l07_ring2 import ring2
from runs.contributions.l07_rybp import rybp
from runs.contributions.l07_yaf2 import Yaf2Recruitment
from runs.nuclear_inventory import acetylated, cell, nucleus, unmarked


class Capture7587(Component):
    source = (
        "CPX-7587 Identifiers. Lump sequential capture into a stable "
        "functional set in 1 T at unit amounts as for CPX-2289. "
        "One equivalent per partner is assumed, retaining unresolved (0) counts."
    )
    ring: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    reader: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    vacant: Stock = reads_amount(U)
    association = parameter(1 / (U * U * U * T), nonnegative=True)
    join = cycle(
        rate=association * ring * scaffold * reader * kinase,
        per_cycle=[spend(1, ring), spend(1, scaffold), spend(1, reader),
                   spend(1, kinase), form(1, vacant)],
        publish_extent=True,
    )


assembled = cell.stock(nucleus, "prc7587_available", U)
bound = cell.stock(nucleus, "prc7587_p300", U)
assembly = Capture7587(ring=ring2, scaffold=pcgf5, reader=rybp, kinase=ck2a2, vacant=assembled)
recruitment = Yaf2Recruitment(available=a.p300, complex_site=assembled, recruited=bound).named("capture_7587")
writer = a.Auts2Acetylation(catalyst=bound, available=unmarked, product=acetylated).named("write_7587")
parts: tuple[Component, ...] = (assembly, recruitment, writer)
start: dict[Stock, Quantity] = {assembled: 0 * U, bound: 0 * U}
