"""A renal epithelial pulse links MAST2 to salt and proton exchange.

Compare Na/K pump turnover and MCT1 proton availability with matched
NHE3 and optional MAST2. Each forward exchange brings one sodium inside
and one proton outside. Preserve both ion totals and count one ATP per
marked exchanger. Index the apical bath by the common outside pools.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_mct1 import h_in, h_out
from runs.contributions.l10_nak import sodium_in, sodium_out
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class ApicalExchange(Component):
    source = (
        "Q6P0Q8. PMID 16159897 reports NHE3 phosphorylation in vitro "
        "and kinase-dependent inhibition in opossum kidney cells. "
        "Assume a single effective inhibitory mark with half residual "
        "activity on human SLC9A3 and no reset during the pulse. Use "
        "1 T transfer at unit partners, equal effective bath volumes, "
        "symmetric dilute exchange at 0.1/T for unit ions and buffered "
        "kinase protons. Proton amounts do not predict pH."
    )
    enzyme: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    ni: Stock = reads_amount(U)
    no: Stock = reads_amount(U)
    hi: Stock = reads_amount(U)
    ho: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    permeability = parameter(0.1 / (U * U * T), nonnegative=True)
    residual = parameter(0.5, nonnegative=True)
    _capacity = permeability * (carrier + residual * modified)
    mark = cycle(rate=activity * enzyme * carrier * atp,
                 per_cycle=[move(1, carrier, modified), move(1, atp, adp)], publish_extent=True)
    uptake = cycle(rate=_capacity * no * hi, per_cycle=[move(1, no, ni), move(1, hi, ho)], publish_extent=True)
    reverse = cycle(rate=_capacity * ni * ho, per_cycle=[move(1, ni, no), move(1, ho, hi)], publish_extent=True)


active = cell.stock(cytosol, "apical_active_mast2", U)
carrier = cell.stock(cytosol, "apical_nhe3", U)
modified = cell.stock(cytosol, "apical_phospho_nhe3", U)
route = ApicalExchange(enzyme=active, carrier=carrier, modified=modified,
                       ni=sodium_in, no=sodium_out, hi=h_in, ho=h_out, atp=atp_c, adp=adp_c).named("mast2_apicalexchange")
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0 * U / T, source="Optional MAST2 supply pulse."),
    degradation(active, 0.05 / T, source="Illustrative 20 T active residence."),
)
start: dict[Stock, Quantity] = {active: 0 * U, carrier: 0 * U, modified: 0 * U}
