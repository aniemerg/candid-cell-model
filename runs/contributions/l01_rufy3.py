"""ARL8-positive endolysosomes compete for retrograde motor pairs.

Q7L099, PMID 35314674 identifies RUFY3 binding GTP-loaded ARL8
and dynein-dynactin. Supply peripheral endolysosomal cargo units
bearing a competent ARL8 site. GTP remains attached across transit.
Resolve the initial inward transport event without nucleotide reset,
fusion or assigning a distance.

Vary RUFY3 at matched peripheral cargo and compare FHF delivery.
Each loaded unit holds one ARL8 cargo, adaptor equivalent, dynein
and dynactin. Return all except cargo to existing free pools on
arrival. Include the carried nucleotide in all three cargo states.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_dynactin import dynein, dynactin
from runs.contributions.l11_fhf import HookLoading
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class EndolysosomeLoading(HookLoading):
    source = (
        "Borrow FHF unit encounter for co-recruitment and 2/T adaptor "
        "access. Assume one effective motor pair, available tracks."
    )


class InwardTransit(Component):
    source = (
        "Match FHF 1 T at unit ATP. Represent one ATP-dependent "
        "advance per cargo equivalent, buffer water and return Pi."
    )
    loaded: Stock = reads_amount(U)
    arrived: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    motor: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    step = parameter(1 / (U * T), nonnegative=True)
    deliver = cycle(rate=step * loaded * atp,
                    per_cycle=[move(1, loaded, arrived), form(1, adaptor), form(1, motor),
                               form(1, scaffold), move(1, atp, adp), form(1, pi)], publish_extent=True)


cargo, adaptor, loaded, arrived = (cell.stock(cytosol, label, U) for label in (
    "peripheral_arl8_gtp_endolysosome", "free_rufy3", "arl8_rufy3_motor", "central_arl8_gtp_endolysosome",
))
parts: tuple[Component, ...] = (
    synthesis(adaptor, 0 * U / T, source="Optional RUFY3 supply."),
    degradation(adaptor, 0.05 / T, source="Borrow FHF 20 T free lifetime."),
    EndolysosomeLoading(cargo=cargo, adaptor=adaptor, motor=dynein, scaffold=dynactin, occupied=loaded),
    InwardTransit(loaded=loaded, arrived=arrived, adaptor=adaptor, motor=dynein,
                  scaffold=dynactin, atp=atp_c, adp=adp_c, pi=phosphate_c),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (cargo, adaptor, loaded, arrived)}
