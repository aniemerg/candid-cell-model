"""An optional AK9 cohort links ATP demand to the existing free GTP pool.

Q5TCS8 GO:0004550 (IEA), 475462 (cytosol IDA). Recombinant human
AK9, PMID 23416111 and UniProt Q5TCS8 substrate specificity, supports
GDP as a diphosphate substrate. Resolve only ATP-driven net recharge,
not GTP donation, reversal or monophosphate kinase activity. Released
GTP can feed existing eIF2 exchange, cyclases and other consumers.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l10_cyclase import gtp, gdp
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class GuanineRecharge(Component):
    source = (
        "Assume low substrate activity with 1/T fractional conversion "
        "at unit ATP and AK9 as in l02_glycan. One ATP per GDP."
    )
    enzyme: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    recharge = cycle(rate=activity * enzyme * donor * substrate,
                     per_cycle=[spend(1, substrate), spend(1, donor), form(1, product), form(1, spent)],
                     publish_extent=True)


active = cell.stock(cytosol, "active_ak9", U)
recharge = GuanineRecharge(enzyme=active, substrate=gdp, product=gtp, donor=atp_c, spent=adp_c)
supply = synthesis(active, 0 * U / T, source="Optional AK9 supply, no supplemental input initially.")
loss = degradation(active, 0.1 / T, source="Borrow 10 T active lifetime from l10_cyclase.")
parts: tuple[Component, ...] = (recharge, supply, loss)
start: dict[Stock, Quantity] = {active: 0 * U}
