"""Resolve MAR06509 chemistry at the human cell surface. Use
CD73 in l10_nt5e per PMC9694112. One FAD yields one AMP and FMN.
At fixed FAD compare RFVT2 entry after matched Golgi apo-TNAP
supply with different zinc availability. Count two zinc per site
through export and retirement, one flavin through extracellular
hydrolysis and uptake. Keep intracellular RFK product distinct.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount
from runs.contributions.l06_plpp3 import phosphate
from runs.contributions.l08_riboflavin import outside
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nt5e import fmn
from runs.contributions.l11_znt5 import mature
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class FlavinRelease(Component):
    source = (
        "PMC9694112 Table 1 soluble human bone ALP FMN Km 0.309 µM. "
        "Borrow for mature GPI-linked TNAP in the RFVT2 1 µM/U bath. "
        "Assume 1 T Golgi transit and 1/T maximal turnover, buffered "
        "water and Mg, low competing phosphate ester load."
    )
    loaded: Stock = reads_amount(U)
    surface: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    vitamin: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    transit = parameter(1 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    deliver = flow(source=loaded, target=surface, rate=transit * loaded, publish_total=True)
    split = cycle(rate=turnover * surface * substrate / (0.309 * U + substrate),
                  per_cycle=[move(1, substrate, vitamin), form(1, pi)], publish_extent=True)


sites = cell.stock(cytosol, "surface_holo_tnap_sites", U)
parts: tuple[Component, ...] = (
    FlavinRelease(loaded=mature, surface=sites, substrate=fmn, vitamin=outside, pi=phosphate),
    Access(pool=mature).named("golgi_tnap_access"),
    degradation(sites, 0.05 / T, source="Keep the 20 T Zn-loaded lifetime after export."),
)
start: dict[Stock, Quantity] = {sites: 0 * U}
