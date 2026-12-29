"""Q7L2Z9. CENP-Q/U assembly contributes to kinetochore PLK1 access.

PMID 33248027 and doi:10.1038/s41467-026-73038-8 support human
CENP-U T98 priming by CDK1 before efficient PLK1 modification of T78.
Use one Q/U pair per OPQU-R module with O/P/R and remaining CCAN
anchoring capacity preassigned to U. This represents an assembly
requirement for localized sites, not a catalytic requirement for Q.

Compare equal mobile PLK1 and CDK1 with limited Q after nuclear envelope
breakdown. Each double mark adds two slots to l09_klhl22 for competition
with gravin. Count half their combined free and occupied increment per
Q/U pair. Resolve transient PLK1 catalysis before stable docking, ignoring
cooperativity after priming. Each phosphate costs one ATP and returns one
ADP. No spontaneous reset of the marks on this assembly interval.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_gravin import free, pair, atp_c, adp_c
from runs.contributions.l05_mitf_gsk import MitfKinase
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l09_klhl22 import site
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class QuContact(BAF45Binding):
    source = "Assume capture at 1/(U T) and 2 T residence before phosphorylation as for gravin."


class PrimeU(MitfKinase):
    source = "Borrow gravin CDK1 unit transfer scale 1/(U² T), retaining primed Q/U at the kinetochore."


class PlkRelay(Component):
    source = "Assume same effective 1/(U² T) for second transfer with rapid local encounters."
    kinase: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    slots: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    k = parameter(1 / (U * U * T), nonnegative=True)
    mark = cycle(rate=k * kinase * primed * donor,
                 per_cycle=[move(1, donor, spent), spend(1, primed), form(2, slots)], publish_extent=True)


q, remainder, assembled, primed = states = tuple(cell.stock(cytosol, key, U) for key in (
    "mitotic_cenpq", "cenp_opur_sets", "anchored_cenp_opqur", "cenp_opqur_pt98",
))
parts: tuple[Component, ...] = (
    QuContact(scaffold=remainder, partner=q, assembled=assembled),
    RemodelerAccess(pool=assembled).named("cenp_opqur_access"),
    PrimeU(enzyme=pair, before=assembled, after=primed, atp=atp_c, adp=adp_c),
    PlkRelay(kinase=free, primed=primed, slots=site, donor=atp_c, spent=adp_c),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
