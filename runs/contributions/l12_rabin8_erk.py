"""PMC4291672. ERK1/2 phosphorylation at S16/S19/S247/S250
and increased Rab8 exchange in biochemical and epithelial cell
studies. Transfer the direction to accessible basal Rabin8 only.
PMID 31204173 supports a distinct WDR44 switch, insufficient for
attributing this exchange gain to AKT.

At equal delivered Rabin8 compare PKD2 arrival and BBSome occupancy
across cytosolic ERK2 inputs. Resolve a complete four-mark cohort,
excluding coat binding during this brief catalytic interval. Count
one Rabin8 per marked unit with four attached phosphates until loss.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l08_rabin8 import gef, resting, active, exchange, gtp, gdp
from runs.contributions.l10_dusp7 import active as erk
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class ExchangeGain(Component):
    source = (
        "Lump four kinase encounters at 1 T per transfer at unit "
        "inputs. Assume double basal exchange per marked GEF and "
        "retain the single original GTP hydrolysis pathway."
    )
    kinase: Stock = reads_amount(U)
    basal: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    displaced: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    write = parameter(0.25 / (U * U * T), nonnegative=True)
    gain = parameter(2, nonnegative=True)
    activate = cycle(rate=write * kinase * basal * atp,
                     per_cycle=[move(1, basal, marked), move(4, atp, adp)])
    load = cycle(rate=gain * exchange.activity * marked * inactive * donor,
                 per_cycle=[move(1, inactive, loaded), move(1, donor, displaced)], publish_extent=True)


marked = cell.stock(cytosol, "basal_rabin8_erk_four_marks", U)
parts: tuple[Component, ...] = (
    ExchangeGain(kinase=erk, basal=gef, marked=marked, inactive=resting, loaded=active,
                 donor=gtp, displaced=gdp, atp=atp_c, adp=adp_c),
    degradation(marked, 0.1 / T, source="Match basal Rabin8 residence. Marks leave with retired protein."),
)
start: dict[Stock, Quantity] = {marked: 0 * U}
