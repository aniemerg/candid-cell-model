"""At equal PKA pulses vary apical MAL and follow internal AQP2
return and osmotic relaxation. Surface stocks count individual pores.
Each four held pores retain one MAL and the same three phosphates as
free apical tetramers. MAL loss applies only while free.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l08_aqp2 import pores, water
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MalRetention(Component):
    source = (
        "P21145 PMID 17940053 kidney association and LLC-PK1 "
        "internalization. Select the surface phosphorylated AQP2 cohort. "
        "Assume one MAL per tetramer and exclude endocytosis until "
        "release. Choose a 1 T encounter at unit MAL and 2 T residence "
        "matching baseline retrieval. Preserve water mobility per pore "
        "and leave insertion unchanged."
    )
    regulator: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    retained: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=association * regulator * available / 4,
                 per_cycle=[move(4, available, retained), spend(1, regulator)], publish_extent=True)
    detach = cycle(rate=off * retained / 4,
                   per_cycle=[move(4, retained, available), form(1, regulator)])


free = cell.stock(cytosol, "apical_free_mal", U)
held = cell.stock(cytosol, "mal_retained_aqp2_pores", U)
parts: tuple[Component, ...] = (
    Access(pool=pores).named("apical_aqp2_access"),
    Access(pool=free).named("apical_mal_access"),
    MalRetention(regulator=free, available=pores, retained=held),
    water.WaterExchange(
        channels=held, na_i=water.sodium_in, na_o=water.sodium_out,
        k_i=water.potassium_in, k_o=water.potassium_out, cl_i=water.chloride_in,
        cl_o=water.chloride_out, inside=water.inside, outside=water.outside,
    ).named("mal_retained_aqp2_water"),
    synthesis(free, 0 * U / T, source="Optional apical MAL delivery."),
    degradation(free, 0.05 / T, source="Assume ten baseline AQP2 surface residences."),
)
start: dict[Stock, Quantity] = {free: 0 * U, held: 0 * U}
