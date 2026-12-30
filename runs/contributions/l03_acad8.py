"""Q9UKU7 RHEA:44180. PMID 12359132 reports an isobutyryl-CoA
Km of 2.6 micromolar for human ACAD8. The 18 micromolar value
belongs to the branched C5 substrate of the isoleucine route.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, move, parameter, reads_amount
from runs.contributions.l09_turnover import shared_draws
from runs.contributions.l03_hibch import precursor
from runs.contributions.l10_etf import oxidized, radical
from runs.contributions.l10_hsd17b10 import echs1
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis


class IsobutyrylOxidation(Component):
    source = (
        "Follow the forward pulse through ECHS1 to S-3-hydroxyisobutyryl-CoA "
        "(Reactome R-HSA-70870). Assume buffered water and protons. "
        "Use GCDH scaling of 1 micromolar/U, two one-electron ETF transfers "
        "and illustrative 2 U ETF midpoint, 1.6/T ceiling. Borrow dilute "
        "hydration rate from the ACADSB branch."
    )
    enzyme: Stock = reads_amount(U)
    acyl: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    enoyl: Stock = reads_amount(U)
    hydratase: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    half = parameter(2.6 * U, nonnegative=True)
    turnover = parameter(1.6 / T, nonnegative=True)
    hydration = parameter(1 / (U * T), nonnegative=True)
    oxidize = cycle(
        rate=turnover * enzyme * acyl / (half + acyl) * acceptor / (2 * U + acceptor),
        per_cycle=[move(1, acyl, enoyl), move(2, acceptor, reduced)], publish_extent=True,
    )
    hydrate = flow(source=enoyl, target=product, rate=hydration * hydratase * enoyl,
                   publish_total=True)


active = cell.stock(matrix, "fad_loaded_acad8_sites", U)
isobutyryl = cell.stock(matrix, "isobutyryl_coa", U)
methacrylyl = cell.stock(matrix, "methacrylyl_coa", U)
reaction = IsobutyrylOxidation(enzyme=active, acyl=isobutyryl, acceptor=oxidized,
                               reduced=radical, enoyl=methacrylyl, hydratase=echs1,
                               product=precursor)
# PMID 29449567 Data 2 row 43. Mean human nondividing hepatocyte
# half-life (111.536 and 137.761 h), assume same for active sites
# at a local 10 min/T.
loss = 0.693147 / (124.6485 * 6 * T)
parts: tuple[Component, ...] = (
    reaction,
    synthesis(active, loss * (1 * U), source="Balance unit FAD-loaded site supply."),
)
# At fixed isobutyryl input, lowering ETF restricts HIBCH supply.
# One CoA remains attached through hydration until HIBCH release.
start: dict[Stock, Quantity] = {active: 1 * U, isobutyryl: 0 * U, methacrylyl: 0 * U}

parts = (*parts, *shared_draws(methacrylyl))
