"""AKT phosphorylation transfers DENND1A out of basal Rab35 exchange.

Supply active AKT1 as a proxy for the insulin response. Compare recycling
versus Golgi sorting at fixed Rab35 supply. Count both DENND1A forms,
two phosphates on each modified molecule and one guanine per Rab35.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share
from runs.contributions.l04_brf1_akt import active as kinase
from runs.contributions.l10_cyclase import gtp, gdp
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_tbc1d10b import gef, inactive, active
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ConnecdennResponse(Component):
    source = (
        "R-HSA-8933446 DENND1A branch. PMID 26055712 insulin-responsive "
        "S536/S538 phosphorylation in adipocytes and disruption of DENN "
        "binding. Assume AKT1 can supply both marks, rapid second transfer "
        "as for BRF1, 2 T effective phosphatase delay and protection from "
        "loss until reset. Hypothesize twofold enhancement of basal exchange "
        "from relief of autoinhibition. No measured fold change. Allocate "
        "GDP-Rab35 at full modified unit hazard with unit GTP."
    )
    akt: Stock = reads_amount(U)
    basal: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    displaced: Stock = reads_amount(U)
    phosphorylation = parameter(1 / (U * U * T), nonnegative=True)
    removal = parameter(0.5 / T, nonnegative=True)
    activity = parameter(2 / (U * U * T), nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    access = share(substrate, capacity=limit * substrate, grant=proportional)
    mark = cycle(rate=phosphorylation * akt * basal * atp,
                 per_cycle=[move(1, basal, modified), move(2, atp, adp)])
    restore = cycle(rate=removal * modified,
                    per_cycle=[move(1, modified, basal), form(2, pi)])
    exchange = cycle(rate=activity * modified * substrate * donor,
                     per_cycle=[move(1, substrate, product), move(1, donor, displaced)],
                     publish_extent=True)


modified = cell.stock(cytosol, "endosomal_dennd1a_ps536_ps538", U)
response = ConnecdennResponse(akt=kinase, basal=gef, modified=modified, atp=atp_c,
                              adp=adp_c, pi=phosphate_c, substrate=inactive,
                              product=active, donor=gtp, displaced=gdp)
parts: tuple[Component, ...] = (response,)
start: dict[Stock, Quantity] = {modified: 0 * U}
