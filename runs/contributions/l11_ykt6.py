"""Mature additional Golgi R-SNARE from farnesylated YKT6.
Compare COG fusion and BET1L redistribution at matched GGPP input.
Count one GGPP spent and one PPi per new double lipid anchor. After
incorporation track available set equivalents across COG and retrieval,
including cis, primed and NSF-bound sets. Repartition of BET1L tracks
capacity only, leaving individual local partners unresolved.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l09_turnover import shared_draws
from runs.contributions.l05_ggtase import ggpp, ppi
from runs.contributions.l11_cog import ready
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class YktMaturation(Component):
    source = (
        "O15498. PMIDs 32128853 and 33035318 mammalian GGTase-III "
        "(PTAR1:RABGGTB) adds geranylgeranyl to previously farnesylated "
        "YKT6, supporting Golgi SNARE assembly. Select intra-Golgi "
        "STX5/GOSR1/BET1L sets as in l11_golgi_nsf, separate from "
        "SEC22B early entry. Assume prior terminal processing complete, "
        "negligible assembly by singly lipidated protein, unit-input "
        "transfer as in l05_ggtase and rapid membrane recruitment "
        "with one set/T formed at unit partners."
    )
    enzyme: Stock = reads_amount(U)
    single: Stock = reads_amount(U)
    double: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    qset: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    association = parameter(1 / (U * T), nonnegative=True)
    mature = cycle(rate=transfer * enzyme * single * donor,
                   per_cycle=[move(1, single, double), move(1, donor, released)], publish_extent=True)
    assemble = cycle(rate=association * double * qset,
                     per_cycle=[move(1, double, available), spend(1, qset)], publish_extent=True)


enzyme, single, double, qset = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "active_ptar1_rabggtb", "farnesyl_ykt6", "double_prenyl_ykt6", "available_stx5_gosr1_bet1l",
    )
)
parts: tuple[Component, ...] = (
    YktMaturation(enzyme=enzyme, single=single, double=double, donor=ggpp, released=ppi,
                  qset=qset, available=ready),
    synthesis(enzyme, 0 * U / T, source="Optional assembled GGTase-III pulse."),
    degradation(enzyme, 0.1 / T, source="Assume 10 T active lifetime over Golgi transit."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}

parts = (*parts, *shared_draws(enzyme, double))
