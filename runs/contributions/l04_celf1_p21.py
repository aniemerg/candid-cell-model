"""PMC1271759 supports p21 translational activation by CUGBP1.
PMC2494712 supports increased CELF1:eIF2 in differentiating myoblasts.
Assume this complex delivers the CELF1-sensitive increment on a supplied
myogenic CDKN1A template. Other initiation routes and calreticulin are
outside this cohort. Reuse spent eIF2 recovery and free ribosomes.

At fixed RNA compare D3-CDK4 pulses for p21 supply to PSME3 and MKRN1.
Each start releases phospho-CELF1 and one spent eIF2. Count one p21 per
completed chain plus initial p21 across free, tagged, bound and retired
states. Nuclear import is implicit. Keep message stable during the pulse.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l06_celf1 as regulator, translation as tr
from runs.contributions.l05_exchange import spent
from runs.contributions.l09_psme3 import client
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CelfInitiation(Component):
    source = (
        "Assume 1/T loading at unit template and complex, followed "
        "by the shared translation 1 T completion scale."
    )
    template: Stock = reads_amount(U)
    complexed: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    used: Stock = reads_amount(U)
    ribosome: Stock = reads_amount(U)
    busy: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    loading = parameter(1 / (U * U * T), nonnegative=True)
    completion = parameter(1 / T, nonnegative=True)
    start_chain = cycle(rate=loading * template * complexed * ribosome,
                        per_cycle=[move(1, ribosome, busy), spend(1, complexed),
                                   form(1, factor), form(1, used)])
    finish = cycle(rate=completion * busy,
                   per_cycle=[move(1, busy, ribosome), form(1, product)], publish_extent=True)


template = cell.stock(cytosol, "myogenic_cdkn1a_mrna", U)
busy = cell.stock(cytosol, "p21_ribosomes", U)
parts: tuple[Component, ...] = (
    Access(pool=regulator.bound).named("celf1_eif2_access"),
    CelfInitiation(template=template, complexed=regulator.bound, factor=regulator.phospho,
                   used=spent, ribosome=tr.free, busy=busy, product=client),
)
start: dict[Stock, Quantity] = {template: 0 * U, busy: 0 * U}
