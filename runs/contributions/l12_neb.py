"""P20929. PMID 20498015 supports thin-filament stabilization in
skeletal myocytes. doi:10.1152/physiol.00016.2010 describes the
seven-module super-repeat. Use an accessible repeat per seven ACTA1
in a remodeling cohort, without a whole-nebulin length assignment.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_acta1 import monomer
from runs.contributions.l12_tnnt1 import SlowGate, calcium, closed, tpm, trimer
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ThinUnitProtection(Component):
    source = (
        "Assume access during the calcium-free interval. Match slow "
        "decoration at 1 T unit inputs with 10 T residence. Only "
        "exposed closed units can disassemble. Set turnover to zero "
        "outside remodeling, compare 0.1/T. Recover seven ADP-actin "
        "monomers and intact TPM3 dimer and troponin. Preserve TNNC1 "
        "calcium kinetics on nebulin-bound units."
    )
    site: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    protected: Stock = reads_amount(U)
    actin: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    troponin: Stock = reads_amount(U)
    bind = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.1 / T, nonnegative=True)
    turnover = parameter(0 / T, nonnegative=True)
    dock = cycle(rate=bind * substrate * site,
                 per_cycle=[move(1, substrate, protected), spend(1, site)])
    leave = cycle(rate=release * protected,
                  per_cycle=[move(1, protected, substrate), form(1, site)])
    erode = cycle(rate=turnover * substrate,
                  per_cycle=[spend(1, substrate), form(7, actin), form(1, dimer), form(1, troponin)],
                  publish_extent=True)


site = cell.stock(cytosol, "skeletal_nebulin_superrepeat", U)
protected = cell.stock(cytosol, "nebulin_slow_unit_closed", U)
opened = cell.stock(cytosol, "nebulin_slow_unit_open", U)
parts: tuple[Component, ...] = (
    Access(pool=closed).named("slow_acta1_closed_access"),
    Access(pool=protected).named("nebulin_closed_access"),
    ThinUnitProtection(site=site, substrate=closed, protected=protected, actin=monomer,
                       dimer=tpm, troponin=trimer),
    SlowGate(calcium=calcium, closed=protected, permissive=opened).named("nebulin_gate"),
)
# At matched remodeling follow NRAP reuse and free calcium. Both new
# unit states hold a repeat and seven ACTA1, only opened holds calcium.
start: dict[Stock, Quantity] = {site: 0 * U, protected: 0 * U, opened: 0 * U}
