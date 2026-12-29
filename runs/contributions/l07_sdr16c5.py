"""Epidermal RDH-E2 partitions free and RBP1-bound retinol.

Q8N3Y7 RHEA:48488 assigns the bound pair. PMID 18926804 supports
ER association, all-trans-retinol oxidation and NAD preference in
human RDH-E2. Treat direct carrier access as conditional because the
RDH16 binding measurements cannot establish the same affinity here.
Resolve the oxidative pulse only. Use cytosolic NAD and buffer protons.

Compare bound access at zero or one with equal epidermal enzyme input.
Free alcohol competes with AWAT2 and bound alcohol with LRAT. Retinal
from the bound branch stays with RBP1 until l11_rdh16 unloads it.
Each conversion retains one retinoid and converts one NAD to NADH.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l06_ldh4 import nad, nadh
from runs.contributions.l08_hsd17b13 import retinal
from runs.contributions.l11_rbp1 import retinol, bound
from runs.contributions.l11_rdh16 import aldehyde
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class EpidermalOxidation(Component):
    source = "Q8N3Y7. Borrow RDH16 1/T turnover and 1 U half responses with competing alcohol forms."
    enzyme: Stock = reads_amount(U)
    alcohol: Stock = reads_amount(U)
    carried: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    retained: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    access = parameter(1, within=(0, 1))
    _rate = turnover * enzyme * donor / (1 * U + donor) / (1 * U + alcohol + access * carried)
    direct = cycle(rate=_rate * alcohol, per_cycle=[move(1, alcohol, product), move(1, donor, reduced)],
                   publish_extent=True)
    complexed = cycle(rate=_rate * access * carried,
                      per_cycle=[move(1, carried, retained), move(1, donor, reduced)], publish_extent=True)


enzyme = cell.stock(cytosol, "er_active_sdr16c5", U)
parts: tuple[Component, ...] = (
    synthesis(enzyme, 0 * U / T, source="Optional epidermal ER input."),
    degradation(enzyme, 0.05 / T, source="Match RDH16 20 T lifetime."),
    EpidermalOxidation(enzyme=enzyme, alcohol=retinol, carried=bound, product=retinal,
                       retained=aldehyde, donor=nad, reduced=nadh).named("sdr16c5_epidermaloxidation"),
)
start: dict[Stock, Quantity] = {enzyme: 0 * U}
