"""R-HSA-419197. Supply smooth MYH11 head equivalents with MYL6
essential and MYL9 regulatory chains. NCBI Gene 4637 reports two
MYL6 isoforms. Pool after translation under equal assembly competence.
One heavy dimer supplies two regulated heads. Only the regulatory
chain is the ROCK2 substrate. l12_rock2 owns modification, l12_actg2
owns subsequent attachment and latch turnover.

Compare matched MYH11 and MYL9 with varying MYL6 precursor in a
visceral muscle pulse. Omit the preassembled modified reporter input.
Count free dimers twice and one of each chain per plain, modified,
attached or latched head. Each loaded message occupies one TAP pair.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import translation as tr
from runs.contributions.l02_mypt1 import plain
from runs.contributions.l04_adar2 import HostDelivery, tap
from runs.contributions.l12_arvcf import long, short
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class SmoothAssembly(Component):
    source = (
        "Lump loading of two matched light-chain sets onto a "
        "prepaired heavy dimer. Assume 1 T completion at unit "
        "inputs and stable assembly. No free head catalysis."
    )
    heavy: Stock = reads_amount(U)
    essential: Stock = reads_amount(U)
    regulatory: Stock = reads_amount(U)
    heads: Stock = reads_amount(U)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    assemble = cycle(rate=capture * heavy * essential * regulatory,
                     per_cycle=[spend(1, heavy), spend(2, essential), spend(2, regulatory),
                                form(2, heads)], publish_extent=True)


heavy, essential, regulatory = stocks = tuple(
    cell.stock(cytosol, name, U) for name in ("myh11_dimers", "free_myl6", "free_myl9")
)
parts: tuple[Component, ...] = (
    SmoothAssembly(heavy=heavy, essential=essential, regulatory=regulatory, heads=plain),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in stocks}
for variant, nuclear in (("myl6_included", long), ("myl6_skipped", short)):
    loaded = cell.stock(nucleus, variant + "_tap", U)
    message, inactive, engaged = tuple(
        cell.stock(cytosol, variant + suffix, U) for suffix in ("_message", "_inactive", "_ribosomes")
    )
    parts += (
        HostDelivery(nuclear=nuclear, receptor=tap.pair, loaded=loaded, message=message).named(variant + "_export"),
        tr.MessageDecay(message=message, inactive=inactive).named(variant + "_decay"),
        tr.Translation(message=message, free=tr.free, engaged=engaged,
                       product=essential).named(variant + "_translation"),
    )
    start.update({s: 0 * U for s in (loaded, message, inactive, engaged)})
