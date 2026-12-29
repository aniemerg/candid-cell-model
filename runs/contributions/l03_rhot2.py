"""Q8IXI1 RHEA:13065. PMID 30513825 Fig 3, isolated human
Miro2 C-terminal domain hydrolyses several NTPs. Extrapolate
ATP and GTP activity to the cytosol-facing domain of outer
membrane RHOT2. Omit UTP and N-terminal reactions. No direct
coupling between hydrolysis and motor displacement inferred.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l07_slc41a1 import mg_in
from runs.contributions.l10_cyclase import gtp, gdp
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MiroHydrolysis(Component):
    source = (
        "Assume equal ATP and GTP binding weights and turnover. "
        "Use 1 U midpoints for each and permissive magnesium "
        "with rapid exchange. Buffer water and protons. Choose "
        "one total hydrolysis per T at saturation."
    )
    enzyme: Stock = reads_amount(U)
    mg: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    gtp: Stock = reads_amount(U)
    gdp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    _rate = turnover * enzyme * mg / (1 * U + mg) / (1 * U + atp + gtp)
    use_atp = cycle(
        rate=_rate * atp, per_cycle=[move(1, atp, adp), form(1, pi)], publish_extent=True,
    )
    use_gtp = cycle(
        rate=_rate * gtp, per_cycle=[move(1, gtp, gdp), form(1, pi)], publish_extent=True,
    )


active = cell.stock(cytosol, "outer_membrane_rhot2", U)
route = MiroHydrolysis(enzyme=active, mg=mg_in, atp=atp_c, adp=adp_c,
                       gtp=gtp, gdp=gdp, pi=phosphate_c)
# PMID 29449567 Data 2 row 3983 primary human nondividing
# hepatocytes. Assume half-life mean 63.317 and 61.345 h for
# membrane-resident protein and local 10 min/T.
loss = 0.693147 / (62.331 * 6 * T)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0 * U / T, source="Optional membrane pulse."),
    degradation(active, loss, source="Hepatocyte turnover proxy above."),
)
# Vary RHOT2 at equal Mg and GTP and compare cyclase access.
# Each phosphate here counts one newly formed ADP or GDP.
start: dict[Stock, Quantity] = {active: 0 * U}
