"""Compare RIOX2 input on the single-protein RPL27A route. Include
marked and unmarked particles in both rRNA and uL15 totals. Each mark
uses one oxygen and 2-oxoglutarate and releases succinate and CO2.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l03_bbox1 import keto, succinate, gas
from runs.contributions.l05_processome import spare
from runs.contributions.l06_rpl27a import particle, assembly
from runs.contributions.l10_maoa import oxygen
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class HistidineHydroxylation(Component):
    source = (
        "Q8IUF8 RHEA:54256 and PMID 23103944. Count one RPL27A His39 "
        "per uL15-bearing precursor. Assume accessibility before nuclear "
        "exit, iron-loaded RIOX2 and rapid cosubstrate exchange with "
        "cytosol. Use 0.5/T marking at unit inputs as in l05_tyw5 and "
        "2/T combined access. Borrow unchanged l06_rpl27a maturation, "
        "discarding mark identity only upon arrival in the spare pool."
    )
    enzyme: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    mature: Stock = reads_amount(U)
    oxygen: Stock = reads_amount(U)
    keto: Stock = reads_amount(U)
    succinate: Stock = reads_amount(U)
    gas: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(precursor, capacity=ceiling * precursor, grant=proportional)
    activity = parameter(0.5 / (U * U * U * T), nonnegative=True)
    mark = cycle(rate=activity * enzyme * precursor * keto * oxygen,
                 per_cycle=[move(1, precursor, marked), move(1, keto, succinate),
                            spend(1, oxygen), form(1, gas)], publish_extent=True)
    finish = flow(source=marked, target=mature, rate=assembly.maturation * marked, publish_total=True)


active = cell.stock(nucleus, "active_riox2", U)
marked = cell.stock(nucleus, "hydroxy_ul15_pre60s", U)
reaction = HistidineHydroxylation(enzyme=active, precursor=particle, marked=marked, mature=spare,
                                 oxygen=oxygen, keto=keto, succinate=succinate, gas=gas)
supply = synthesis(active, 0 * U / T, source="Optional nucleolar RIOX2 cohort.")
loss = degradation(active, 0.1 / T, source="Borrow 10 T nuclear lifetime from GTPBP4.")
parts: tuple[Component, ...] = (reaction, supply, loss)
start: dict[Stock, Quantity] = {active: 0 * U, marked: 0 * U}
