"""Compare available fusion sites and IDS arrival with variable
CLINT1 and fixed neuronal AP1A. In the short pulse, capture competes
with VTI1B pairing before budding. Count selected in both VTI1B and
coat totals. Empty and selected each hold CLINT1, AP1A and clathrin.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l08_vti1b import vti
from runs.contributions.l09_clvs1 import adaptor, lattice
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class EpsinSorting(Component):
    source = (
        "R-HSA-434362 CLINT1 recruitment. doi:10.1038/nature06353 "
        "human epsinR and mouse Vti1b domains Kd 22 uM. Extend "
        "to accessible human VTI1B, without inferring direct VAMP2 "
        "recognition from co-occurrence. Use the CLVS1 coat site "
        "equivalent and assume AP1A present, 1 T unit encounters "
        "and 2 T residence. No conversion between U and molarity."
    )
    epsin: Stock = reads_amount(U)
    ap: Stock = reads_amount(U)
    coat: Stock = reads_amount(U)
    empty: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    selected: Stock = reads_amount(U)
    recruitment = parameter(1 / (U * U * T), nonnegative=True)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    assemble = cycle(rate=recruitment * epsin * ap * coat,
                     per_cycle=[move(1, epsin, empty), spend(1, ap), spend(1, coat)])
    detach = cycle(rate=release * empty,
                   per_cycle=[move(1, empty, epsin), form(1, ap), form(1, coat)])
    sort = cycle(rate=capture * empty * cargo,
                 per_cycle=[move(1, empty, selected), spend(1, cargo)], publish_extent=True)
    unload = cycle(rate=release * selected,
                   per_cycle=[move(1, selected, empty), form(1, cargo)])


epsin = cell.stock(cytosol, "recruitable_clint1", U)
empty = cell.stock(cytosol, "clint1_ap1a_clathrin", U)
selected = cell.stock(cytosol, "clint1_ap1a_clathrin_vti1b", U)
parts: tuple[Component, ...] = (
    EpsinSorting(epsin=epsin, ap=adaptor, coat=lattice, empty=empty, cargo=vti, selected=selected),
    Access(pool=epsin).named("clint1_access"),
    Access(pool=empty).named("clint1_coat_access"),
    synthesis(epsin, 0 * U / T, source="Optional endosomal epsinR pulse."),
    degradation(epsin, 0.05 / T, source=(
        "Borrow CLVS1 20 T free lifetime. PMID 29449567 Data 2 row "
        "899 hepatocyte half-lives 38.175 and 45.826 h lack neuronal T mapping."
    )),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (epsin, empty, selected)}
