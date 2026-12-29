"""CPX-26613, PMID 36103578. Select the ASF1B branch with one
cytosolic H3.1-H4 dimer per carrier. Nuclear Ran-GTP displaces
the intact cargo from IPO4 into the CAF-1 handoff pool. One Ran
and one IPO4 travel back, generating Ran-GDP and one phosphate.
Assume no ASF1B re-export over this interval.

Replace nuclear held input with cytosolic components. Compare CAF-1
loading and H3K9 site arrival with competing S7 import at matched
Ran supply. Each cytosolic cargo or loaded carrier holds one of each
histone and ASF1B. Loaded and returning each count one IPO4.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_asf1b import held
from runs.contributions.l05_ipo9 import Ipo9Return, DirectRibosomalImport, x
from runs.contributions.l09_asdurf import Complementation
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class AsfHistoneLoading(Complementation):
    source = "Assume stable capture at the nuclear ASF1B rate 1/(U T)."


class HistoneImport(DirectRibosomalImport):
    source = "Borrow S7 unit encounter, 1 T escape and Ran-dependent transit scales for this cargo."


class HistoneCarrierReturn(Ipo9Return):
    source = "Reuse IPO9 basal and RanGAP-assisted hydrolysis before carrier reuse."


asf, dimer, cargo, carrier, loaded = states = tuple(cell.stock(cytosol, name, U) for name in (
    "cytosolic_asf1b", "cytosolic_h31_h4", "cytosolic_asf1b_h31_h4", "free_ipo4", "ipo4_asf1b_h31_h4",
))
returning = cell.stock(nucleus, "ipo4_ran_gtp", U)
parts: tuple[Component, ...] = (
    AsfHistoneLoading(subunit=asf, partners=dimer, complete=cargo),
    HistoneImport(cargo=cargo, carrier=carrier, bound=loaded, ran=x.ran_gtp, returning=returning, delivered=held),
    HistoneCarrierReturn(returning=returning, carrier=carrier, gap=x.gap, gdp=x.ran_gdp, pi=x.phosphate_c),
    Access(pool=carrier).named("ipo4_recruitment"),
    Access(pool=loaded).named("ipo4_cargo_release"),
    synthesis(carrier, 0 * U/T, source="Optional mobile IPO4 pulse."),
    degradation(carrier, 0.1/T, source="Borrow free IPO9 10 T mean lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (*states, returning)}
