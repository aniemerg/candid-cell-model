"""Human-GEM MAR02201. l10_pparg supplies 3-oxoeicosanoyl-CoA
from ACACA malonyl and stearoyl-CoA via translated ELOVL3. Follow
that product on the cytosolic ER face. PMC2973002 supports human
C18:0 extension. PMID 38422897 supports HACD2-TECR coupling. Keep
their intermediate explicit, with no transfer to matrix l03_c20.

Vary ELOVL3 transcript at equal stearoyl supply and follow NADPH
competition with C18 production in l05_tecr. Count one C20 chain and
one CoA across the four C20 states, plus the upstream liberated CoA.
Each reduction oxidizes one NADPH. Buffer protons and water.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l02_hacd1 import tecr
from runs.contributions.l05_txnrd1 import nadph, nadp
from runs.contributions.l10_pparg import product as keto
from runs.contributions.l12_hsd17b12 import ElongationMiddleSteps, hsd, hacd2
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class C20Reduction(Component):
    source = "Transfer the TECR dilute C18 coefficient 1/(U² T) to trans-2-eicosenoyl-CoA."
    enzyme: Stock = reads_amount(U)
    chain: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    reduce = cycle(rate=activity * enzyme * chain * reduced,
                   per_cycle=[move(1, chain, product), move(1, reduced, spent)], publish_extent=True)


hydroxy, trans, c20 = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "er_3r_hydroxyeicosanoyl_coa", "er_trans_2_eicosenoyl_coa", "eicosanoyl_coa",
    )
)
parts: tuple[Component, ...] = (
    ElongationMiddleSteps(reductase=hsd, dehydratase=hacd2, reduced=nadph, oxidized=nadp,
                          keto=keto, hydroxy=hydroxy, enoyl=trans).named("er_c20_middle"),
    C20Reduction(enzyme=tecr, chain=trans, product=c20, reduced=nadph, spent=nadp),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
