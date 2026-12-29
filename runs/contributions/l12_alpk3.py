"""Q96L96, optional striated muscle state. McNamara et al.
doi:10.1038/s44161-023-00219-9 observe ALPK3-dependent M-band
localization of SQSTM1 with unchanged total SQSTM1 in human-derived
cardiomyocytes. Direct kinase activity is disputed (PMC10697696).
Represent reversible localization alone. No ATP cost or phosphosite
assignment. One effective site holds one p62 cluster, an accounting
unit without a claim of direct molecular binding or exact stoichiometry.

At fixed p62 input, compare mitochondrial patch capture with and without
M-band sites. Add retained to the p62 balance across mitochondrial and
aggresome routes. Occupied sites remain protected until release.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l03_sqstm1 import receptor
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MbandLocalization(Component):
    source = __doc__
    available: Stock = reads_amount(U)
    cluster: Stock = reads_amount(U)
    retained: Stock = reads_amount(U)
    # Match l03_sqstm1 capture and residence for equal competition.
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(available, capacity=ceiling * available, grant=proportional)
    bind = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    localize = cycle(rate=bind * available * cluster,
                     per_cycle=[move(1, available, retained), spend(1, cluster)], publish_extent=True)
    detach = cycle(rate=off * retained, per_cycle=[move(1, retained, available), form(1, cluster)],
                   publish_extent=True)


sites = cell.stock(cytosol, "m_band_alpk3_sites", U)
retained = cell.stock(cytosol, "m_band_alpk3_sqstm1", U)
parts: tuple[Component, ...] = (
    MbandLocalization(available=sites, cluster=receptor, retained=retained),
    synthesis(sites, 0 * U / T, source="Optional assembled M-band sites only."),
    degradation(sites, 0.05 / T, source="Assume free site lifetime tenfold cluster residence."),
)
start: dict[Stock, Quantity] = {sites: 0 * U, retained: 0 * U}
