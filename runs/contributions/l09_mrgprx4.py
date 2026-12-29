"""Conditional MRGPRX4-positive sensory cell with external DCA.

Q96LA9 rows 619638–619639 identify P50148 and PLC signaling. PMID
31500698 reports DCA responses in cells expressing human MRGPRX4.
Compare bath DCA absent vs present with a finite surface receptor
cohort. Sum bound and free separately for ligand and receptor. Count
GNAQ-bound guanine nucleotides alongside shared soluble GTP and GDP.
Surface and external handles follow the l12_grm1 boundary convention.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, proportional,
    reads_amount, share, spend,
)
from runs.contributions.l05_bdkrb2 import dag, ip3, pip2, plc
from runs.contributions.l10_cyclase import gdp, gtp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class BileAcidSignal(Component):
    source = (
        "Borrow synthetic l12_grm1 one-site binding and exchange, l11_rgs3 "
        "basal hydrolysis and l05_bdkrb2 PLC activation scale. Assume stable "
        "receptor and G protein cohorts during the pulse, abundant beta-gamma, "
        "buffered water and Pi. PLC abundance follows its existing turnover. "
        "Assume additive inputs at low activation, ignoring PLC competition."
    )
    ligand: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    displaced: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    backbone: Stock = reads_amount(U)
    head: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    activation = parameter(1 / (U * U * T), nonnegative=True)
    basal = parameter(0.25 / T, nonnegative=True)
    cleavage = parameter(1 / (U * T), nonnegative=True)
    # One resting Gq supply for all receptors. Retain the illustrative
    # 2/T limit used previously by both TACR2 and OXTR.
    gq_limit = parameter(2 / T, nonnegative=True)
    gq_access = share(resting, capacity=gq_limit * resting, grant=proportional)
    bind = cycle(rate=association * ligand * receptor,
                 per_cycle=[spend(1, ligand), spend(1, receptor), form(1, occupied)])
    unbind = cycle(rate=release * occupied,
                   per_cycle=[spend(1, occupied), form(1, ligand), form(1, receptor)])
    exchange = cycle(rate=activation * occupied * resting * donor,
                     per_cycle=[move(1, resting, active), move(1, donor, displaced)],
                     publish_extent=True)
    hydrolyze = flow(source=active, target=resting, rate=basal * active)
    cleave = cycle(rate=cleavage * enzyme * lipid * active / (active + 1 * U),
                   per_cycle=[spend(1, lipid), form(1, backbone), form(1, head)],
                   publish_extent=True)


dca = cell.stock(cytosol, "deoxycholate_outside", U)
free = cell.stock(cytosol, "surface_mrgprx4", U)
bound = cell.stock(cytosol, "deoxycholate_mrgprx4", U)
resting = cell.stock(cytosol, "gnaq_gdp", U)
active = cell.stock(cytosol, "gnaq_gtp", U)
signal = BileAcidSignal(
    ligand=dca, receptor=free, occupied=bound, resting=resting, active=active,
    donor=gtp, displaced=gdp, enzyme=plc, lipid=pip2, backbone=dag, head=ip3,
)
parts: tuple[Component, ...] = (signal,)
# No sensory receptor or bath challenge by default. Synthetic resting GNAQ unit.
start: dict[Stock, Quantity] = {
    free: 0 * U, bound: 0 * U, dca: 0 * U, resting: 1 * U, active: 0 * U,
}
