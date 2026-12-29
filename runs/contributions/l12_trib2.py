"""Q92519, PMID 20410507. TRIB2-dependent C/EBP-alpha turnover
requires COP1 interaction. Restrict to accessible nuclear p42 and
leave p30 unchanged as a comparison. Assume the shared COP1:DET1
assembly supports this client. At fixed CEBPA translation compare
free p42 and c-Jun tagging. Count each held, tagged, occupied and
processed p42 once. Only ternary also withholds a COP1 assembly.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l09_cop1 as cop
from runs.contributions.l04_cebpa import p42
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import synthesis, degradation


class TribCapture(BAF45Binding):
    source = "Assume sequential 1:1 client and ligase capture at 1/(U T), release at 0.5/T as for c-Jun."


class TribTransfer(Component):
    source = (
        "Borrow c-Jun 1 T unit donor transfer. Commit one nuclear "
        "donor package and return both ligase and adaptor before "
        "delivery to a shared proteasome. No TRIB2 kinase activity."
    )
    occupied: Stock = reads_amount(U)
    ligase: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    package: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    transfer = parameter(1 / (U * T), nonnegative=True)
    tag = cycle(rate=transfer * occupied * package,
                per_cycle=[move(1, occupied, tagged), spend(1, package),
                           form(1, ligase), form(1, adaptor)], publish_extent=True)


free, pair, ternary, tagged, busy, products = states = tuple(
    cell.stock(nucleus, name, U) for name in (
        "nuclear_trib2", "trib2_cebpa_p42", "cop1_trib2_cebpa_p42",
        "tagged_cebpa_p42", "proteasome_cebpa_p42", "cebpa_p42_peptides",
    )
)
parts: tuple[Component, ...] = (
    TribCapture(scaffold=free, partner=p42, assembled=pair).named("trib2_capture"),
    TribCapture(scaffold=pair, partner=cop.ligase, assembled=ternary).named("trib2_cop1"),
    TribTransfer(occupied=ternary, ligase=cop.ligase, adaptor=free,
                 package=cop.nuclear_donor, tagged=tagged),
    cop.Delivery(extracted=tagged, available=cop.nuclear_slots, occupied=busy).named("deliver_cebpa_p42"),
    cop.Process(bound=busy, free=cop.nuclear_slots, products=products).named("process_cebpa_p42"),
    *(cop.Access(pool=s).named(f"trib2_access_{i}") for i, s in enumerate((p42, free, pair, ternary))),
    synthesis(free, 0 * U / T, source="Optional nuclear TRIB2 delivery."),
    degradation(free, 0.1 / T, source="Assume same 10 T lifetime as free p42."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
