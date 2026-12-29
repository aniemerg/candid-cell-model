"""Optional replication-independent linker histone message.

NCBI Gene 3005 identifies human H1-0 as intronless and replication
independent. Use it as an illustrative SLBP-independent cargo for
R-HSA-158484. The event does not establish H1-0-specific kinetics.
Reserve one ALY-bearing TREX equivalent during loading and transit.
Only ALY need travel with the message. Collapse recycling and scaffold
reassembly into eIF4E capture, retaining NXT1 with TAP. Count one each
of TAP pair, ALY and RNA at the pore. Delayed exchange therefore limits
both spliced RNA export and SLBP-dependent H2A transport.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs.contributions import l04_nxf1 as tap, l04_trex_loading as trex, translation as tr
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


class H10Export(Component):
    source = (
        "Assume 1 T loading plus transit at unit partners as for TAP, "
        "2/T TREX ceiling as for its bound state, 1 T for exchange at 1 U "
        "eIF4E and a 4 T template lifetime as in MessageDecay."
    )
    message: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    pore: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    template: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    transit = parameter(1 / (U * U * T), nonnegative=True)
    exchange = parameter(1 / (U * T), nonnegative=True)
    loss = parameter(0.25 / T, nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(scaffold, capacity=ceiling * scaffold, grant=proportional)
    deliver = cycle(
        rate=transit * message * receptor * scaffold,
        per_cycle=[spend(1, message), spend(1, receptor), spend(1, scaffold), form(1, pore)],
    )
    release = cycle(
        rate=exchange * pore * factor,
        per_cycle=[spend(1, pore), spend(1, factor), form(1, template),
                   form(1, scaffold), form(1, receptor)],
        publish_extent=True,
    )
    silence = cycle(
        rate=loss * template,
        per_cycle=[spend(1, template), form(1, factor), form(1, inactive)],
    )


message = cell.stock(nucleus, "mature_h1_0_message", U)
pore = cell.stock(cytosol, "tap_aly_h1_0_at_pore", U)
factor = cell.stock(cytosol, "available_eif4e", U)
template = cell.stock(cytosol, "eif4e_h1_0_message", U)
inactive = cell.stock(cytosol, "inactive_h1_0_message", U)
engaged = cell.stock(cytosol, "h1_0_ribosomes", U)
protein = cell.stock(cytosol, "soluble_h1_0", U)
parts: tuple[Component, ...] = (
    H10Export(message=message, receptor=tap.pair, scaffold=trex.free, pore=pore,
              factor=factor, template=template, inactive=inactive),
    tr.Translation(message=template, free=tr.free, engaged=engaged,
                   product=protein).named("translate_h1_0"),
    degradation(protein, 0.1 / T, source="Borrow 10 T soluble H4 lifetime."),
)
start: dict[Stock, Quantity] = {
    message: 0 * U, pore: 0 * U, factor: 1 * U, template: 0 * U, inactive: 0 * U,
    engaged: 0 * U, protein: 0 * U,
}
