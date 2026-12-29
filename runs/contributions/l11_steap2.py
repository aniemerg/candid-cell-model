"""At fixed endosomal ferric pulse compare DMT1 export and ferritin
loading with varying STEAP2. The lumen and labile pools both use iron
pairs. One NADPH becomes NADP per reduced pair. No metal crosses the
membrane until DMT1 operates.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, proportional, reads_amount, share
from runs.contributions.l05_txnrd1 import nadp, nadph
from runs.contributions.l11_steap3 import ferric, ferrous
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class FerricReduction(Component):
    source = (
        "Q8NFT2 reverse RHEA:71767. PMC10659578 purified STEAP2 "
        "electron transfer supports NADPH, FAD, heme and ferric substrate. "
        "Select iron over the inferred copper annotation. Assume effective "
        "FAD availability and loaded heme. Buffer protons. Borrow the "
        "STEAP3 ferric 1 U midpoint and 1/T maximum at unit NADPH. "
        "Component redox rates are not whole-cycle turnover. Share "
        "ferric pairs above two pool equivalents/T."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(substrate, capacity=limit * substrate, grant=proportional)
    transfer = parameter(1 / (U * T), nonnegative=True)
    reduce = cycle(rate=transfer * enzyme * donor * substrate / (1 * U + substrate),
                   per_cycle=[move(1, substrate, product), move(1, donor, oxidized)],
                   publish_extent=True)


enzyme = cell.stock(cytosol, "endosomal_holo_steap2", U)
parts: tuple[Component, ...] = (
    FerricReduction(enzyme=enzyme, substrate=ferric, product=ferrous, donor=nadph, oxidized=nadp),
    synthesis(enzyme, 0 * U / T, source="Optional active endosomal cohort."),
    degradation(enzyme, 0.05 / T, source="Borrow STEAP3 illustrative 20 T lifetime."),
)
start: dict[Stock, Quantity] = {enzyme: 0 * U}
