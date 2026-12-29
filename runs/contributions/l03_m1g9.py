"""R-HSA-6787591. PMC3526285 demonstrates human mitochondrial
tRNA Ile G9 methylation by TRMT10C–SDR5C1. Reuse the Lys-route
partners and donor. PMC9976931 summarizes weaker charging of a
fully unmodified transcript than native RNA. Five marks differ.
Vary the isolated G9 contribution as a hypothesis, retaining
charging on both forms and counting only the first loading pulse.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs.contributions.l03_trmt10c import PurineNine, active, sdr5c1
from runs.contributions.l03_mettl8 import sam, sah
from runs.contributions.l03_rars2 import amp, ppi
from runs.contributions.l10_exchange import atp_m
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class IleCharging(Component):
    source = (
        "Borrow matrix RARS2 dilute coefficient for marked RNA. Assume "
        "half that activity before marking and compare with equal rates. "
        "At unit inputs allow both demands on Ile and both fates of "
        "unmarked RNA. No inference about tRNA turnover."
    )
    enzyme: Stock = reads_amount(U)
    amino: Stock = reads_amount(U)
    bare: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    loaded_bare: Stock = reads_amount(U)
    loaded_marked: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    amp: Stock = reads_amount(U)
    ppi: Stock = reads_amount(U)
    early = parameter(0.05 / (U * U * U * T), nonnegative=True)
    late = parameter(0.1 / (U * U * U * T), nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    rna = share(bare, capacity=limit * bare, grant=proportional)
    substrate = share(amino, capacity=limit * amino, grant=proportional)
    before = cycle(
        rate=early * enzyme * amino * bare * atp,
        per_cycle=[spend(1, amino), spend(1, bare), spend(1, atp),
                   form(1, loaded_bare), form(1, amp), form(1, ppi)],
        publish_extent=True,
    )
    after = cycle(
        rate=late * enzyme * amino * marked * atp,
        per_cycle=[spend(1, amino), spend(1, marked), spend(1, atp),
                   form(1, loaded_marked), form(1, amp), form(1, ppi)],
        publish_extent=True,
    )


iars2, amino, bare, marked, first, second = (
    cell.stock(matrix, name, U) for name in (
        "active_iars2", "isoleucine", "mt_ile_before_m1g9", "mt_ile_m1g9",
        "ile_trna_before_m1g9", "ile_trna_m1g9",
    )
)
writer = PurineNine(enzyme=active, partner=sdr5c1, donor=sam, product=sah,
                    unmarked=bare, folded=marked).named("ile_trmt10c")
charging = IleCharging(enzyme=iars2, amino=amino, bare=bare, marked=marked,
                       loaded_bare=first, loaded_marked=second, atp=atp_m, amp=amp, ppi=ppi)
parts: tuple[Component, ...] = (
    writer, charging,
    synthesis(iars2, 0.05 * U / T, source="Balance a unit active IARS2 pool."),
    degradation(iars2, 0.05 / T, source="Borrow illustrative RARS2 lifetime of 20 T."),
)
# With unit Ile and bare RNA vary writer activity. Sum both free and
# both charged forms for RNA. Charged RNA alone counts AMP made here.
start: dict[Stock, Quantity] = {
    iars2: 1 * U, amino: 0 * U, bare: 0 * U, marked: 0 * U, first: 0 * U, second: 0 * U,
}
