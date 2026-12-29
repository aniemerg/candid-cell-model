"""PMC7515705 Figs 4, 8 and S8C. Human mitochondrial evidence
supports a late assembly defect without detectable rRNA processing
change. Use 1:1 YBEY:p32 equivalents from co-purification, without
specifying oligomer size. Model proposed uS11m delivery to an added
12S-containing cohort already carrying MRPS10 and MRPS33. Other
late partners permissive. No nuclease reaction assigned.

At equal precursor and imported MRPS11 vary p32 and compare matrix
translation material remaining. Count each MRPS11 free, loaded or
in a new small subunit. Each precursor yields one shared particle.
Retain the delivery pair through repeated handoffs.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l03_mrps10 as ribosome
from runs.contributions.l05_cap import CapPartner
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MitoS11Delivery(Component):
    source = "Borrow 1 T unit association from MRPS10 assembly for loading and insertion."
    pair: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    small: Stock = reads_amount(U)
    encounter = parameter(1 / (U * T), nonnegative=True)
    load = cycle(rate=encounter * pair * cargo, per_cycle=[move(1, pair, loaded), spend(1, cargo)])
    deliver = cycle(rate=encounter * loaded * precursor,
                    per_cycle=[move(1, precursor, small), move(1, loaded, pair)], publish_extent=True)


ybey, p32, pair, cargo, loaded, precursor = states = tuple(
    cell.stock(matrix, name, U) for name in (
        "available_ybey", "available_c1qbp", "ybey_p32", "available_mrps11",
        "ybey_p32_mrps11", "small_subunits_lacking_mrps11",
    )
)
parts: tuple[Component, ...] = (
    synthesis(ybey, 0 * U / T, source="Optional mature matrix delivery."),
    degradation(ybey, 0.05 / T, source="Assume 20 T free lifetime exceeding delivery delay."),
    Access(pool=ybey).named("ybey_access"),
    Access(pool=pair).named("ybey_p32_access"),
    # Assume 1 T unit binding and 10 T residence for the stable delivery pair.
    CapPartner(cap=ybey, partner=p32, occupied=pair,
               association=1 / (U * T), dissociation=0.1 / T).named("ybey_p32_pair"),
    MitoS11Delivery(pair=pair, cargo=cargo, loaded=loaded, precursor=precursor, small=ribosome.small),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
