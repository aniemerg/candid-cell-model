"""Glutamine-dependent cytosolic CTP synthesis feeds PCYT2.

At matched UTP compare U6 extension and CDP-ethanolamine formation
across CTPS2 abundance. Transfer one glutamine amide to each pyrimidine
and hydrolyze one ATP. Count CTP with downstream cytidyl products.
GTP activates without being consumed. Buffer magnesium, water and protons.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l05_snat1 import glutamine
from runs.contributions.l06_tpk1 import utp
from runs.contributions.l08_vglut1 import glutamate
from runs.contributions.l10_cyclase import gtp
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l12_sgpl1 import ctp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CytidineSynthesis(Component):
    source = (
        "Q9NRF8 RHEA:26426. PMID 20739275 human CTPS2 isolated from "
        "HEK293 cells, pH 8.1. Use annotated apparent ATP and UTP Km "
        "20 and 190 micromolar at local 100 micromolar/U. Assume unit "
        "U scales for glutamine, GTP activation and CTP feedback, and "
        "1/T turnover per active tetramer site as in PCYT2. Lump assembly "
        "and phosphorylation into the active amount. No filament cooperativity."
    )
    enzyme: Stock = reads_amount(U)
    uridine: Stock = reads_amount(U)
    cytidine: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    regulator: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    _capacity = turnover * enzyme * regulator / (1 * U + regulator) * donor / (1 * U + donor)
    _rate = _capacity * atp / (0.2 * U + atp) * uridine / (1.9 * U + uridine)
    convert = cycle(rate=_rate * (1 * U) / (1 * U + cytidine),
                    per_cycle=[move(1, uridine, cytidine), move(1, donor, acid),
                               move(1, atp, adp), form(1, pi)], publish_extent=True)


active = cell.stock(cytosol, "active_ctps2_sites", U)
reaction = CytidineSynthesis(enzyme=active, uridine=utp, cytidine=ctp, donor=glutamine,
                             acid=glutamate, atp=atp_c, adp=adp_c, pi=phosphate_c, regulator=gtp)
parts: tuple[Component, ...] = (
    reaction,
    synthesis(active, 0.05 * U / T, source="Assume balanced delivery at one U active sites."),
    degradation(active, 0.05 / T, source="Borrow 20 T illustrative PRPS2 lifetime."),
)
start: dict[Stock, Quantity] = {active: 1 * U}
