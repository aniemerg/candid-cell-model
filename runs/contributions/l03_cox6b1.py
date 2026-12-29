"""P14854, PMC10398661. One peripheral IMS COX6B1 per human
CO3 module. Assume a final CHCHD4-dependent oxidation by analogy
to the yeast Cox12 disulfide relay. The exact human oxidant and
assembly order remain uncertain. Pool earlier oxidation steps.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions import translation as tr
from runs.contributions.l02_gfer import oxidized, reduced
from runs.contributions.l03_timm23_sort import ready3, with_6b
from runs.contributions.l03_tom_transit import TomTransit, free
from runs.contributions.l03_uqcc6 import FinalSubunit
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol, matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class ImsCox6bFolding(Component):
    source = (
        "Borrow TIM9 final disulfide formation at unit encounter "
        "rate. One reduced CHCHD4 per final pair. Use matrix "
        "index for IMS clients as in GFER."
    )
    oxidant: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    chain: Stock = reads_amount(U)
    folded: Stock = reads_amount(U)
    encounter = parameter(1 / (U * T), nonnegative=True)
    fold = cycle(rate=encounter * oxidant * chain,
                 per_cycle=[move(1, oxidant, spent), move(1, chain, folded)], publish_extent=True)


message, engaged, cargo, outer = (
    cell.stock(cytosol, "cox6b1_" + name, U) for name in ("mrna", "ribosomes", "precursor", "tom_bound")
)
ims = cell.stock(matrix, "ims_cox6b1_final_thiol_pair", U)
folded = cell.stock(matrix, "ims_folded_cox6b1", U)
# PMID 29449567 row 1003. Provisional free lifetime from
# hepatocyte half-lives 153.935 and 84.693 h at 10 min/T.
loss = 0.693147 / (119.314 * 6 * T)
parts: tuple[Component, ...] = (
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=cargo).named("translate_cox6b1"),
    TomTransit(pore=free, cargo=cargo, engaged=outer, delivered=ims).named("cox6b1_passage"),
    ImsCox6bFolding(oxidant=oxidized, spent=reduced, chain=ims, folded=folded),
    # Match COX6A1 joining at 0.5/(U T).
    FinalSubunit(precursor=ready3, subunit=folded, product=with_6b).named("cox6b1_join"),
    Access(pool=folded).named("folded_cox6b1_access"),
    degradation(folded, loss, source="Mean total turnover proxy. Large replicate spread."),
)
# Compare TIM9 maturation and IV assembly at fixed CHCHD4.
# Both CO3 states retain HIGD2A until the COXFA4 exchange.
start: dict[Stock, Quantity] = {s: 0 * U for s in (message, engaged, cargo, outer, ims, folded)}
