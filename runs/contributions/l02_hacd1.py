"""One ER elongation round after formation of a 3R-hydroxyacyl-CoA.

B0YJ81 9192 (EXP), 9203 (IDA, isoform 1), 9195-6 (IEA). Track
very-long-chain equivalents on the cytosolic ER face, not matrix
beta-oxidation substrates. PMID 38422897, human HACD/TECR in vitro
study, supports linked steps. Strong evidence for HACD2-TECR does
not establish obligatory channeling for HACD1. Expose the intermediate.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions.l05_txnrd1 import nadph, nadp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class EnoylSupply(Component):
    source = (
        "RHEA:33767 dehydration followed by one NADPH-dependent TECR "
        "reduction. Water and protons implicit. Assume net forward rates "
        "of 1 U/T at unit stocks to resolve redox-dependent accumulation."
    )
    hacd: Stock = reads_amount(U)
    tecr: Stock = reads_amount(U)
    hydroxy: Stock = reads_amount(U)
    enoyl: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    dehydration = parameter(1 / (U * T), nonnegative=True)
    reduction = parameter(1 / (U * U * T), nonnegative=True)
    dehydrate = flow(source=hydroxy, target=enoyl, rate=dehydration * hacd * hydroxy)
    reduce = cycle(rate=reduction * tecr * enoyl * donor,
                   per_cycle=[spend(1, enoyl), spend(1, donor), form(1, product), form(1, spent)],
                   publish_extent=True)


hacd, tecr, hydroxy, enoyl, product = (
    cell.stock(cytosol, "er_" + name, U)
    for name in ("hacd1_1", "tecr", "vl_hydroxyacyl_coa", "vl_trans_enoyl_coa", "vl_acyl_coa")
)
route = EnoylSupply(hacd=hacd, tecr=tecr, hydroxy=hydroxy, enoyl=enoyl,
                    product=product, donor=nadph, spent=nadp)
parts: tuple[Component, ...] = (route,) + tuple(
    part for stock in (hacd, tecr)
    for part in (synthesis(stock, 0.1 * U / T, source="Assume balanced ER insertion at 1 U."),
                 degradation(stock, 0.1 / T, source="Assume a 10 T mean active lifetime."))
)
start: dict[Stock, Quantity] = {
    hacd: 1 * U, tecr: 1 * U, hydroxy: 0 * U, enoyl: 0 * U, product: 0 * U,
}


from runs.protein_lifetimes import lifetime as measured_lifetime

life_tecr = measured_lifetime("TECR", tecr)
parts = life_tecr.renew(parts)
start.update(life_tecr.start)
