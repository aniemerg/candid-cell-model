"""Supplemental ER DPM subunits above l12_gmds bulk turnover.

At matched GDP-mannose, Dol-P and DPM1 compare DPM3 alone and with
DPM2. Include both assembly states in DPM1/3 totals, GDP release
with Dol-P-Man production, and GMDS diversion in the sugar balance.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_gmds import dpm, mannose, dol_p, donor, gdp, partition
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class DpmStabilization(Component):
    source = (
        "Q9P2X0 PMID 10835346 human DPM complex, mammalian cell "
        "reconstitution. DPM3 stabilizes DPM1 and DPM2 increases "
        "activity roughly tenfold. Borrow this ratio for the partial "
        "complex at equal effective enzyme U, not a measured kcat. "
        "Assume one of each with 1 T unit encounters and rapid donor "
        "flip as for the trimer. DPM2 joins the residual active pair."
    )
    one: Stock = reads_amount(U)
    three: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    two: Stock = reads_amount(U)
    mature: Stock = reads_amount(U)
    sugar: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    charged: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    residual = parameter(0.1, within=(0, 1))
    anchor = cycle(rate=binding * one * three, per_cycle=[move(1, one, pair), spend(1, three)])
    complete = cycle(rate=binding * pair * two, per_cycle=[move(1, pair, mature), spend(1, two)])
    transfer = cycle(rate=residual * partition.transfer * pair * sugar * carrier,
                     per_cycle=[spend(1, sugar), spend(1, carrier), form(1, charged), form(1, product)],
                     publish_extent=True)


one, two, three, pair = states = tuple(cell.stock(cytosol, name, U) for name in (
    "free_dpm1", "er_free_dpm2", "er_free_dpm3", "er_dpm1_dpm3"))
parts: tuple[Component, ...] = (
    DpmStabilization(one=one, two=two, three=three, pair=pair, mature=dpm,
                     sugar=mannose, carrier=dol_p, charged=donor, product=gdp),
    *(Access(pool=s).named(s.key.replace(".", "_") + "_assembly_access") for s in (one, three, pair)),
    degradation(one, 0.2 / T, source="Assume orphan DPM1 lasts 5 T."),
    degradation(three, 0.2 / T, source="Assume orphan DPM3 lasts 5 T without DPM2."),
    degradation(pair, 0.1 / T, source="Assume intermediate stability between orphan and trimer."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
