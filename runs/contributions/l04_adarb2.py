"""Q9NS39, PMID 31552420 Fig 4. Wild-type ADAR3 associates with
EGR1 and DUSP1 RNA in a human neuronal cell line. Test protection
as one explanation for transcript abundance. The experiment does
not localize the stabilization step. Assume a nuclear occupancy
window (UniProt nuclear localization) in which 3' binding delays both
decay and export until release. Do not treat enrichment as affinity.
No editing or chemistry by ADAR3.

Compare matched optional neuronal messages with and without ADAR3 for
timing of free TAP and cumulative terminal loss. Each message occupies
at most one ADAR3 or TAP. Account for free plus both held states in
ADAR3 totals. Cytosolic messages leave this model after inactivation.
"""
from cellmodel import Component, Quantity, Stock, T, U, external, flow, parameter, reads_amount
from runs.contributions import l04_adar2 as delivery, translation as tr
from runs.contributions.l05_cap import CapPartner
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class ExposedLoss(Component):
    source = "Borrow generic 4 T message lifetime as an assumed nuclear loss window."
    message: Stock = reads_amount(U)
    loss = parameter(0.25 / T, nonnegative=True)
    decay = flow(source=message, target=external("rna_fragments"),
                 rate=loss * message, publish_total=True)


free = cell.stock(nucleus, "free_adarb2", U)
targets = {
    gene: (cell.stock(nucleus, gene + "_nuclear_message", U),
           cell.stock(nucleus, gene + "_adar3", U),
           cell.stock(nucleus, gene + "_tap", U),
           cell.stock(cytosol, gene + "_message", U),
           cell.stock(cytosol, gene + "_inactive", U))
    for gene in ("egr1", "dusp1")
}
parts: tuple[Component, ...] = (
    synthesis(free, 0 * U / T, source="Optional nuclear ADAR3 pulse."),
    degradation(free, 0.05 / T, source="Assume 20 T free lifetime."),
    Access(pool=free).named("adar3_access"),
    # Equal 2/(U T) binding and 0.5/T release as for HuD.
    *(part for gene, (rna, held, loaded, exported, inactive) in targets.items() for part in (
        Access(pool=rna).named(gene + "_nuclear_access"),
        CapPartner(cap=rna, partner=free, occupied=held).named(gene + "_adar3_capture"),
        ExposedLoss(message=rna).named(gene + "_nuclear_loss"),
        delivery.HostDelivery(nuclear=rna, receptor=delivery.tap.pair, loaded=loaded,
                              message=exported).named(gene + "_tap_export"),
        tr.MessageDecay(message=exported, inactive=inactive).named(gene + "_message_decay"),
    )),
)
start: dict[Stock, Quantity] = {free: 0 * U}
start.update({s: 0 * U for pools in targets.values() for s in pools})
