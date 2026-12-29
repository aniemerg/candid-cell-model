"""R-HSA-9792581. PMID 24788042 supports SDC1-tail-dependent
uptake involving syntenin and alpha-actinin. Assume permissive
actinin, one exchangeable syntenin per loaded SDC1 and return of
syntenin after delivery. Track lysosomal SDC1 separately from
recycled or ILV-sorted receptors. Compare GPC3 and perlecan HS
salvage against the SDC1-ALIX route with no other HPSE input.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l12_sdc1_mvb import surface, syntenin, TailBinding
from runs.contributions.l02_hpse_lysosome import active, lysosome
from runs.contributions.l09_lrp2_tcn2 import ctsl, acid
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class HsDelivery(Component):
    source = (
        "Assume 1 T transit and acid-permitted cathepsin L activation "
        "as for TCN2 at 1/T and 1 U midpoints. Pool linker cuts, water "
        "buffered. One 65 kDa precursor yields one 8/50 kDa enzyme set."
    )
    carrier: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    protease: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    fragments: Stock = reads_amount(U)
    transit = parameter(1 / T, nonnegative=True)
    rate = parameter(1 / T, nonnegative=True)
    deliver = cycle(rate=transit * carrier, per_cycle=[move(1, carrier, cargo), form(1, adaptor)])
    mature = cycle(rate=rate * protease * cargo / (1 * U + cargo) * acid / (1 * U + acid),
                   per_cycle=[move(1, cargo, enzyme), form(1, receptor), form(1, fragments)],
                   publish_extent=True)


precursor, bound, adapted = (cell.stock(cytosol, key, U) for key in (
    "external_prohpse", "sdc1_prohpse", "syntenin_sdc1_prohpse"))
cargo, receptor, linker = (cell.stock(lysosome, key, U) for key in (
    "lysosomal_sdc1_prohpse", "spent_sdc1", "hpse_linker_equivalents"))
parts: tuple[Component, ...] = (
    TailBinding(scaffold=surface, partner=precursor, assembled=bound).named("sdc1_prohpse_capture"),
    TailBinding(scaffold=bound, partner=syntenin, assembled=adapted).named("syntenin_prohpse"),
    Access(pool=syntenin).named("syntenin_prohpse_access"),
    Access(pool=bound).named("sdc1_prohpse_access"),
    Access(pool=adapted).named("adapted_prohpse_access"),
    HsDelivery(carrier=adapted, adaptor=syntenin, cargo=cargo, protease=ctsl, acid=acid,
               enzyme=active, receptor=receptor, fragments=linker),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (precursor, bound, adapted, cargo, receptor, linker)}
