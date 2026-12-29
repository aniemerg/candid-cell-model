"""Track basal retinal cGMP synthesis and loss of GCAP1-accessible
cyclase on RD3 capture. GCAP1-dependent output stays an incremental
rate. Count one active-site equivalent per free or held cyclase.
"""
from cellmodel import Component, Quantity, Stock, U, T, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l05_gcap1 import cyclase, gtp, cgmp, ppi
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class BasalRetGC(Component):
    source = (
        "PMID 21928830 basal retinal membrane assay without GCAP. "
        "Km GTP 1.31 mM vs 1.57 mM at 30 nM RD3, difference not "
        "significant. Use common 1.31 U at assumed 1 mM/U. Vmax "
        "3.5 to 1.4 nmol/min/mg rhodopsin. Approximate the 0.4 ratio "
        "by complete inhibition of occupied cyclase with 1.5/(U T) "
        "on and 1/T off at a reference 1 U free RD3. No binding Kd "
        "inferred. Assume weak basal 0.02/T, leaving the existing "
        "GCAP-dependent coefficient untouched. Mg buffered."
    )
    enzyme: Stock = reads_amount(U)
    inhibitor: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    cyclic: Stock = reads_amount(U)
    ppi: Stock = reads_amount(U)
    association = parameter(1.5 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    # Enable the basal arm only in the retinal scenario (retinal=1).
    retinal = parameter(0, within=(0, 1))
    turnover = parameter(0.02 / T, nonnegative=True)
    km = parameter(1.31 * U, within=(0.001, 1000))
    bind = cycle(rate=association * enzyme * inhibitor,
                 per_cycle=[move(1, enzyme, held), spend(1, inhibitor)])
    release = cycle(rate=off * held, per_cycle=[move(1, held, enzyme), form(1, inhibitor)])
    cyclize = cycle(rate=retinal * turnover * enzyme * donor / (km + donor),
                    per_cycle=[move(1, donor, cyclic), form(1, ppi)], publish_extent=True)


free = cell.stock(cytosol, "retinal_rd3", U)
held = cell.stock(cytosol, "rd3_retgc1", U)
parts: tuple[Component, ...] = (
    BasalRetGC(enzyme=cyclase, inhibitor=free, held=held, donor=gtp, cyclic=cgmp, ppi=ppi),
    Access(pool=cyclase).named("retgc1_access"),
    Access(pool=free).named("retinal_rd3_access"),
    synthesis(free, 0 * U / T, source="Optional retinal RD3 supply."),
    degradation(free, 0.1 / T, source="Borrow free RetGC1 lifetime."),
)
start: dict[Stock, Quantity] = {free: 0 * U, held: 0 * U}
