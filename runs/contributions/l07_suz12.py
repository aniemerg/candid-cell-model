"""Free SUZ12 competes with THRA1 for PIAS2 isoform 2 and charged UBC9.

R-HSA-4615873, PMID 18628979 report SUZ12 association with UBC9
and enhanced SUMOylation by PIASXbeta. Use a pulse of surplus SUZ12
outside assembled PRC2 partner sets. The physiological effect on PRC2
is unresolved. Do not withdraw cores or change H3K27 methylation.
Track one SUMO1 per tagged SUZ12 and allow return by effective editing.

A PIAS2-bound client delays THRA1 licensing until tag transfer or
dissociation. Only successful transfer returns unloaded UBC9. Include
the intermediate in both SUZ12 and ligase totals, with one SUMO1 in
the product until deconjugation.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l09_arf import charged, free, released
from runs.contributions.l10_thra import pias2b
from runs.nuclear_inventory import cell, nucleus


class Suz12Capture(BAF45Binding):
    source = "PMID 18628979. Assume 1/(U T) PIAS2-2 encounter and 2 T residence."


class Suz12Transfer(Component):
    source = "Borrow THRA1 unit-donor 1/T transfer after binding and ARF 0.5/T effective editing."
    client: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    ligase: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    sumo: Stock = reads_amount(U)
    k = parameter(1 / (U * T), nonnegative=True)
    editing = parameter(0.5 / T, nonnegative=True)
    tag = cycle(rate=k * held * donor,
                per_cycle=[move(1, held, tagged), move(1, donor, spent), form(1, ligase)],
                publish_extent=True)
    edit = cycle(rate=editing * tagged, per_cycle=[move(1, tagged, client), form(1, sumo)])


client = cell.stock(nucleus, "free_suz12", U)
held = cell.stock(nucleus, "pias2b_suz12", U)
tagged = cell.stock(nucleus, "sumo1_suz12", U)
parts: tuple[Component, ...] = (
    Suz12Capture(scaffold=pias2b, partner=client, assembled=held),
    Suz12Transfer(client=client, held=held, tagged=tagged, ligase=pias2b,
                  donor=charged, spent=free, sumo=released),
    RemodelerAccess(pool=pias2b).named("pias2b_access"),
    RemodelerAccess(pool=held).named("pias2b_suz12_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (client, held, tagged)}
