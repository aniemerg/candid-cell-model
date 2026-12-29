"""PMID 11036079. Reticulocyte lysate supports CDC37 association
with immature HRI and stimulation of its competence for activation.
Follow a selected productive cohort from newly completed chains,
lumping cotranslational engagement into first capture. Heme control
remains with l01_hri, which also owns active loss. Replace its
initial active pulse by equal inactive input. No client-independent
kinase activation by the cochaperone.

Vary primed CDC37 and compare CDK4 recruitment and eIF2B trapping.
Both intermediates retain one CDC37, only the latter one HSP90
dimer. Count one HRI through release and subsequent active loss.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_hri import hri
from runs.contributions.l02_cdc37 import primed, empty, atp_c, adp_c, phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class HriCompetence(Component):
    source = (
        "Borrow CDC37-CDK4 1/(U T) association and ATP turnover. "
        "Assume one effective HSP90 ATP cycle per productive release. "
        "Pool HRI subsequent self-activation into existing heme response."
    )
    helper: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    recruitment = parameter(1 / (U * T), nonnegative=True)
    processing = parameter(1 / (U * T), nonnegative=True)
    capture = cycle(rate=binding * helper * client,
                    per_cycle=[move(1, client, pair), spend(1, helper)])
    recruit = cycle(rate=recruitment * pair * dimer,
                    per_cycle=[move(1, pair, engaged), spend(1, dimer)])
    leave = cycle(rate=processing * engaged * atp,
                  per_cycle=[move(1, engaged, ready), form(1, dimer), form(1, helper),
                             move(1, atp, adp), form(1, pi)], publish_extent=True)


client, pair, engaged = states = tuple(cell.stock(cytosol, name, U) for name in (
    "immature_hri", "cdc37_hri", "hsp90aa1_cdc37_hri",
))
parts: tuple[Component, ...] = (
    HriCompetence(helper=primed, client=client, pair=pair, dimer=empty, engaged=engaged,
                  ready=hri, atp=atp_c, adp=adp_c, pi=phosphate_c),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
