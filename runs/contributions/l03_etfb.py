"""P38117, CPX-2731 and human PDB 1EFV. Count one ETFA,
one ETFB, one structural AMP and one FAD per new ETF dimer.
Assume pairing before cofactor capture as a bookkeeping order.
Carry both ligands through MCAD, methylation and ETFDH cycles.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import translation as tr
from runs.contributions.l03_rars2 import amp
from runs.contributions.l03_slc25a32 import inside
from runs.contributions.l10_etf import oxidized
from runs.expression_inventory import cytosol, matrix
from runs.nuclear_inventory import cell


class EtfMaturation(Component):
    source = (
        "Set pairing and lumped loading to one event/T at unit "
        "inputs, as in matrix Rieske loading. Assume no exchange "
        "or loss in this short pulse relative to hepatocyte ETFB "
        "half-lives 136 and 161 h (PMID 29449567 row 1518)."
    )
    alpha: Stock = reads_amount(U)
    beta: Stock = reads_amount(U)
    apo: Stock = reads_amount(U)
    flavin: Stock = reads_amount(U)
    nucleotide: Stock = reads_amount(U)
    holo: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    loading = parameter(1 / (U * U * T), nonnegative=True)
    pair = cycle(rate=association * alpha * beta,
                 per_cycle=[spend(1, alpha), spend(1, beta), form(1, apo)])
    mature = cycle(rate=loading * apo * flavin * nucleotide,
                   per_cycle=[move(1, apo, holo), spend(1, flavin), spend(1, nucleotide)],
                   publish_extent=True)


alpha = cell.stock(matrix, "imported_etfa", U)
beta = cell.stock(matrix, "imported_etfb", U)
apo = cell.stock(matrix, "apo_etfa_etfb", U)
message = cell.stock(cytosol, "etfb_mrna", U)
engaged = cell.stock(cytosol, "etfb_ribosomes", U)
parts: tuple[Component, ...] = (
    # Approximate import as fast after ribosome release.
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=beta).named("translate_etfb"),
    EtfMaturation(alpha=alpha, beta=beta, apo=apo, flavin=inside, nucleotide=amp, holo=oxidized),
)
# Vary ETFB at fixed ETFA and AMP. Every new carrier displaces one
# available FAD from SDHA loading and can reduce Q via ETFDH.
start: dict[Stock, Quantity] = {s: 0 * U for s in (alpha, beta, apo, message, engaged)}
