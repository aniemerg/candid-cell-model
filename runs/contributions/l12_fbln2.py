"""PMID 11038354. SPR gives calcium-dependent nanomolar binding
to aggrecan lectin domains. EM shows HA-aggrecan crosslinking.
Competition was measured against tenascin-R. Extend exclusion to
the tenascin-C route as a hypothesis for a single accessible G3.
Hepatocyte totals cannot set extracellular dimer availability.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l02_acan import retained
from runs.contributions.l11_pkd1l3 import bath
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class FibulinBridge(Component):
    source = (
        "One available contact per dimer arm. Assume rapid calcium "
        "equilibration with 1 U half-response and negligible buffering "
        "by the tracer cohort. Borrow TNC bridge residence of 10 T and "
        "assume 2 T single contact residence and 1 T capture per arm "
        "at unit partner with saturating calcium. No molar conversion."
    )
    dimer: Stock = reads_amount(U)
    ca: Stock = reads_amount(U)
    aggregate: Stock = reads_amount(U)
    single: Stock = reads_amount(U)
    paired: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(single, capacity=limit * single, grant=proportional)
    association = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    unpair = parameter(0.1 / T, nonnegative=True)
    _capture = association * aggregate * ca / (ca + 1 * U)
    bind = cycle(rate=2 * _capture * dimer,
                 per_cycle=[move(1, dimer, single), spend(1, aggregate)])
    release = cycle(rate=off * single, per_cycle=[move(1, single, dimer), form(1, aggregate)])
    bridge = cycle(rate=_capture * single,
                   per_cycle=[move(1, single, paired), spend(1, aggregate)], publish_extent=True)
    detach = cycle(rate=unpair * paired, per_cycle=[move(1, paired, single), form(1, aggregate)])


dimer = cell.stock(cytosol, "matrix_fbln2_dimer", U)
single = cell.stock(cytosol, "fbln2_acan_ha_hapln1", U)
paired = cell.stock(cytosol, "fbln2_paired_acan_ha_hapln1", U)
parts: tuple[Component, ...] = (
    FibulinBridge(dimer=dimer, ca=bath, aggregate=retained, single=single, paired=paired),
)
# Compare tenascin capture under equal HA supply. Single + twice paired
# counts sequestered ACAN, HAPLN1 and sets of ten HA repeats.
start: dict[Stock, Quantity] = {dimer: 0 * U, single: 0 * U, paired: 0 * U}
