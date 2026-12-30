"""Q9Y6E7 GO:0140803, RHEA:56612. Matrix localization and transfer
to assay proteins (PMID 17715127) do not establish a specific
endogenous cysteine substrate. Supply eligible sites only as an
optional tracer. For an identified partner use DLAT lipoyl removal
(row 787894, PMID 25525879 and RHEA:63640). Assume one limiting
lipoyl site per accessible active PDC unit. Count inactive complexes
separately from phosphorylation so PDP cannot restore missing lipoate.

Either reaction cleaves one NAD+, releasing nicotinamide without NADH.
Only subsequent changes to oxidative flux affect NADH. At unit NAD
and SIRT4 assume a 10 T delipoylation time and a tenfold slower
exploratory transfer rate to distinguish the uncertain minor route.
Ignore repair and doubly modified states over the pulse."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis
from cellmodel import share, proportional
from runs.contributions.l03_pdk4 import pdc
from runs.contributions.l03_oxidation import nad


class MatrixSirtuin(Component):
    source = __doc__
    enzyme: Stock = reads_amount(U)
    nam: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    lipoyl_adpr: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    pdc: Stock = reads_amount(U)
    nad: Stock = reads_amount(U)
    removal = parameter(0.1 / (U * U * T), nonnegative=True)
    transfer = parameter(0.01 / (U * U * T), nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(pdc, capacity=ceiling * pdc, grant=proportional)
    delipoylate = cycle(
        rate=removal * enzyme * nad * pdc,
        per_cycle=[spend(1, pdc), spend(1, nad), form(1, inactive),
                   form(1, nam), form(1, lipoyl_adpr)], publish_extent=True,
    )
    modify = cycle(
        rate=transfer * enzyme * nad * acceptor,
        per_cycle=[spend(1, acceptor), spend(1, nad), form(1, modified), form(1, nam)],
        publish_extent=True,
    )


enzyme = cell.stock(matrix, "active_sirt4", U)
nam = cell.stock(matrix, "nicotinamide", U)
inactive = cell.stock(matrix, "delipoylated_pdc", U)
lipoyl_adpr = cell.stock(matrix, "lipoyl_adpr", U)
acceptor = cell.stock(matrix, "sirt4_candidate_thiols", U)
modified = cell.stock(matrix, "sirt4_adpr_sites", U)
reaction = MatrixSirtuin(
    enzyme=enzyme,
    nam=nam,
    inactive=inactive,
    lipoyl_adpr=lipoyl_adpr,
    acceptor=acceptor,
    modified=modified,
    pdc=pdc,
    nad=nad,
)
# Newly supplied SIRT4 must acquire Zn(2+) before catalysis.
# The initial competent amount already includes its ligand. bl_cof_sirt4
# releases it on retirement using this same hazard for occupied sites.
from runs.expression_inventory import matrix as sirt4_location
from runs.nuclear_inventory import cell as sirt4_inventory
from runs.contributions.l09_turnover import Access as sirt4_access
sirt4_unloaded = sirt4_inventory.stock(sirt4_location, "sirt4_unloaded", U)
sirt4_retirement = 0.1 / T

parts: tuple[Component, ...] = (reaction, *(
    process for enzyme in (enzyme,) for process in (
        synthesis(sirt4_unloaded, 0.1 * U / T, source="Assume balanced supply at 1 U active enzyme."),
        degradation(sirt4_unloaded, sirt4_retirement, source="Assume slow loss with 10 T mean lifetime."),
    )
))
start: dict[Stock, Quantity] = {
    enzyme: 1 * U,
    nam: 0 * U,
    inactive: 0 * U,
    lipoyl_adpr: 0 * U,
    acceptor: 0 * U,
    modified: 0 * U,
}
start[sirt4_unloaded] = 0 * U
parts = (*parts,
    sirt4_access(pool=sirt4_unloaded).named("bl_sirt4_unloaded_access"),
    sirt4_access(pool=enzyme).named("bl_sirt4_competent_access"),
)
