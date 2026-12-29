"""Compare eEF1D input at fixed EEF1B2 and EEF1G. Follow accessible
EEF1A1 into ABTB1 tagging versus nucleotide loading. Include bound
GDP and GTP in nucleotide balances. Reuse existing GTP dissociation.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_eef1a1 import loaded
from runs.contributions.l09_abtb1 import client
from runs.contributions.l10_cyclase import gdp, gtp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ElongationExchange(Component):
    source = (
        "Reactome R-HSA-156910 cytosolic 1:1:1 exchange unit, PMID "
        "20964681. Closed short subunit pulse. Treat accessible EEF1A1 "
        "as nucleotide-free after release. Resolve net forward exchange "
        "under GTP excess. Assume 1/T at unit inputs for assembly, GDP "
        "capture and exchange. GEF retained. No ribosomal hydrolysis here."
    )
    alpha: Stock = reads_amount(U)
    beta: Stock = reads_amount(U)
    gamma: Stock = reads_amount(U)
    gef: Stock = reads_amount(U)
    apo: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    gdp: Stock = reads_amount(U)
    gtp: Stock = reads_amount(U)
    assembly = parameter(1 / (U * U * T), nonnegative=True)
    capture = parameter(1 / (U * T), nonnegative=True)
    exchange = parameter(1 / (U * U * T), nonnegative=True)
    assemble = cycle(rate=assembly * alpha * beta * gamma,
                     per_cycle=[spend(1, alpha), spend(1, beta), move(1, gamma, gef)])
    bind = cycle(rate=capture * apo * gdp, per_cycle=[move(1, apo, inactive), spend(1, gdp)])
    reload = cycle(rate=exchange * gef * inactive * gtp,
                   per_cycle=[move(1, inactive, active), spend(1, gtp), form(1, gdp)],
                   publish_extent=True)


alpha, beta, gamma, gef, inactive = (
    cell.stock(cytosol, name, U) for name in (
        "eef1b2", "eef1d", "eef1g", "active_eef1b", "eef1a1_gdp",
    )
)
parts: tuple[Component, ...] = (
    ElongationExchange(alpha=alpha, beta=beta, gamma=gamma, gef=gef,
                       apo=client, inactive=inactive, active=loaded, gdp=gdp, gtp=gtp),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (alpha, beta, gamma, gef, inactive)}
