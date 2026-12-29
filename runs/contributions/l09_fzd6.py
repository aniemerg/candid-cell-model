"""O60353. PMC11231576 supports ZNRF3-mediated FZD6
internalization. doi:10.1038/s41467-019-14149-3 FZD6 and
DVL2 recruitment assays in human cells. Supply a conditional
DVL-recruiting surface cohort with WNT input permissive. Test
whether RSPO withdrawal of ZNRF3 changes DVL2 available to
PIP5K1B. Hold one adaptor until dissociation. Track marked and
sorted receptors separately without inferring later recycling.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l06_dvl2 import free
from runs.contributions.l09_rnf43 import FrizzledWithdrawal
from runs.contributions.l09_turnover import Access
from runs.contributions.l09_znrf3 import active, donor
from runs.contributions.l12_tgfb1i1 import InhibitorBinding
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Fzd6Recruitment(InhibitorBinding):
    source = (
        "Assume reversible DVL2 retention for 2 T after a 1 T "
        "unit-input encounter. Ligase accessibility restricted "
        "to free receptor as a spatial competition hypothesis."
    )


class Fzd6Entry(FrizzledWithdrawal):
    source = (
        "Borrow matched RNF43-FZD5 unit transfer, one charged "
        "package and 2 T uptake delay. Keep ZNRF3 catalytic."
    )


surface, held, marked, sorted_pool = (cell.stock(cytosol, name, U) for name in (
    "surface_fzd6", "surface_fzd6_dvl2", "marked_fzd6", "sorted_fzd6",
))
parts: tuple[Component, ...] = (
    Fzd6Recruitment(inhibitor=surface, partner=free, bound=held),
    Fzd6Entry(ligase=active, package=donor, surface=surface, marked=marked, sorted_pool=sorted_pool),
    Access(pool=free).named("available_dvl2_access"),
    Access(pool=surface).named("surface_fzd6_access"),
    synthesis(surface, 0 * U / T, source="Optional FZD6 pulse."),
    degradation(surface, 0.1 / T, source="Borrow FZD5 10 T surface lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (surface, held, marked, sorted_pool)}
