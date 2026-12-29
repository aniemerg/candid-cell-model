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
from runs.contributions import l04_cpsf6 as processing, l09_srrt as cap, l08_nup98 as npc
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


class H10Export(Component):
    source = (
        "Assume 1 T each for packaging, docking and passage at unit partners as for TAP, "
        "2/T TREX ceiling as for its bound state, 1 T for exchange at 1 U "
        "eIF4E and a 4 T template lifetime as in MessageDecay."
    )
    message: Stock = reads_amount(U)
    cbc: Stock = reads_amount(U)
    cpsf: Stock = reads_amount(U)
    packaged: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    resident: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    pore: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    template: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    # R-HSA-77594. Resolve the CBC and CPSF occupancy of mature
    # cargo, treating their rapid capture as an effective packaging
    # step. Use CPSF73 machinery as a proxy for one complete CPSF.
    # The nuclear pore face releases both factors before passage.
    packaging = parameter(1 / (U * U * T), nonnegative=True)
    passage = parameter(1 / (U * T), nonnegative=True)
    transit = parameter(1 / (U * U * T), nonnegative=True)
    exchange = parameter(1 / (U * T), nonnegative=True)
    loss = parameter(0.25 / T, nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(scaffold, capacity=ceiling * scaffold, grant=proportional)
    package = cycle(
        rate=packaging * message * cbc * cpsf,
        per_cycle=[spend(1, message), spend(1, cbc), spend(1, cpsf), form(1, packaged)],
    )
    dock = cycle(
        rate=transit * packaged * receptor * scaffold,
        per_cycle=[spend(1, packaged), spend(1, receptor), spend(1, scaffold),
                   form(1, docked), form(1, cbc), form(1, cpsf)], publish_extent=True,
    )
    # Pore-associated NUP98 proxies channel availability as in l08_hikeshi.
    deliver = cycle(rate=passage * docked * (resident + primed),
                    per_cycle=[spend(1, docked), form(1, pore)])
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


packaged = cell.stock(nucleus, "cbc_cpsf_h1_0", U)
docked = cell.stock(nucleus, "tap_aly_h1_0_nuclear_face", U)
message = cell.stock(nucleus, "mature_h1_0_message", U)
pore = cell.stock(cytosol, "tap_aly_h1_0_at_pore", U)
factor = cell.stock(cytosol, "available_eif4e", U)
template = cell.stock(cytosol, "eif4e_h1_0_message", U)
inactive = cell.stock(cytosol, "inactive_h1_0_message", U)
engaged = cell.stock(cytosol, "h1_0_ribosomes", U)
protein = cell.stock(cytosol, "soluble_h1_0", U)
parts: tuple[Component, ...] = (
    Access(pool=processing.enzyme).named("cpsf73_access"),
    H10Export(cbc=cap.free, cpsf=processing.enzyme, packaged=packaged, docked=docked,
              resident=npc.resident, primed=npc.primed, message=message, receptor=tap.pair, scaffold=trex.free, pore=pore,
              factor=factor, template=template, inactive=inactive),
    tr.Translation(message=template, free=tr.free, engaged=engaged,
                   product=protein).named("translate_h1_0"),
    degradation(protein, 0.1 / T, source="Borrow 10 T soluble H4 lifetime."),
)
start: dict[Stock, Quantity] = {
    packaged: 0 * U, docked: 0 * U,
    message: 0 * U, pore: 0 * U, factor: 1 * U, template: 0 * U, inactive: 0 * U,
    engaged: 0 * U, protein: 0 * U,
}
