"""Human-GEM MAR12250 and its ER counterpart MAR12251 describe
the same conjugation. Use only ER activity and select UGT2B7
conditionally from the gene rule. PMID 8244999 found human liver
UGT2B4 immunoinhibition specific to hyodeoxycholate over hyocholate.
Assume rapid delivery of a finite HCA pulse to the ER. Borrow
bilirubin model 1/T turnover, 1 U donor half scale and 10 T enzyme
lifetime. Assume 1 U HCA half scale. Each retained 6-O conjugate
(CHEBI:136906) uses one SLC35D1 donor and releases one ER UDP.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis
from runs.contributions.l08_bilirubin import lumen, udp


class HyocholateTransfer(Component):
    source = __doc__
    active: Stock = reads_amount(U)
    hca: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    lumen: Stock = reads_amount(U)
    udp: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    transfer = cycle(
        rate=turnover * active * hca / (half + hca) * lumen / (1 * U + lumen),
        per_cycle=[spend(1, hca), spend(1, lumen), form(1, product), form(1, udp)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "er_active_ugt2b7", U)
hca = cell.stock(cytosol, "er_hyocholate", U)
product = cell.stock(cytosol, "er_hyocholate_6_glucuronide", U)
reaction = HyocholateTransfer(
    active=active,
    hca=hca,
    product=product,
    lumen=lumen,
    udp=udp,
)
parts: tuple[Component, ...] = (reaction, *(
    process for enzyme in (active,) for process in (
        synthesis(enzyme, 0 * U / T, source="No sustained supply in the conditional pulse."),
        degradation(enzyme, 0.1 / T, source="Assume slow loss with 10 T mean lifetime."),
    )
))
start: dict[Stock, Quantity] = {
    active: 0 * U,
    hca: 0 * U,
    product: 0 * U,
}
