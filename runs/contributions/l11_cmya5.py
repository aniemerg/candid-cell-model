"""Replace supplied ready RyR2 with an equal amount of remote
tetramers. Vary CMYA5 message and follow AKAP6 marking and release
through Cav1.2. Count four subunits per remote or delivered channel.
The committed scaffold counts CMYA5 only, never a second channel.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions import translation as tr
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_cav12 import ready
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class DyadPositioning(Component):
    source = (
        "Q8N3K9 doi:10.1038/s41467-022-29902-4 developing mouse "
        "cardiomyocytes, CMYA5 at Z lines precedes positioning of "
        "RyR2-positive junctional SR. Assume one competent scaffold "
        "allotment per newly positioned channel, stable over the "
        "calcium pulse. Borrow RyR2 assembly 1 T delay at unit "
        "partners. No direct activation by PKA or direct molecular "
        "stoichiometry inferred."
    )
    site: Stock = reads_amount(U)
    committed: Stock = reads_amount(U)
    remote: Stock = reads_amount(U)
    positioned: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    dock = cycle(rate=capture * site * remote,
                 per_cycle=[move(1, site, committed), move(1, remote, positioned)], publish_extent=True)


message, inactive, engaged, site, committed, remote = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "cmya5_mrna", "inactive_cmya5_mrna", "cmya5_ribosomes", "available_z_line_cmya5",
        "positioned_dyad_cmya5", "unpositioned_sr_ryr2_tetramer",
    )
)
parts: tuple[Component, ...] = (
    tr.MessageDecay(message=message, inactive=inactive).named("cmya5_decay"),
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=site,
                   turnover=0.1 / T).named("translate_cmya5"),
    DyadPositioning(site=site, committed=committed, remote=remote, positioned=ready),
    Access(pool=site).named("cmya5_access"),
    degradation(site, 0.05 / T, source="Assume free 20 T lifetime and 10 T translation plus "
                "targeting for the large scaffold, borrowing RBM20-dependent RyR2 translation scale."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
