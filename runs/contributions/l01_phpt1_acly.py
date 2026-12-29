"""PHPT1 intercepts a precharged ATP-citrate lyase pulse.

PMID 16219293 addresses human PHPT1 peptide activity. PMID 12788074
supports liver ATP-citrate lyase as a phosphatase substrate. Transfer
to the human His760 intermediate described in PMC6509486. Compare
a matched precharged fraction with variable PHPT1 activity and follow
first-turn acetyl-CoA delivery and MDH1 substrate. Accessibility and
the importance of this short circuit in intact cells are unknown.

Replace equal active ACLY by precharged enzyme. Each supplied unit
already carries one terminal ATP phosphate with ADP released before
the pulse. Both exits return the enzyme for ordinary ATP-consuming
cycles and release one phosphate. Only productive exit spends one
citrate and CoA to give oxaloacetate and acetyl-CoA.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_acly import acly, citrate_c, coa, donor, oaa, phosphate_c
from runs.contributions.l12_phpt1 import active
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ChargedLyase(Component):
    source = (
        "Borrow KCNN4 low-load 1/(U T) hydrolysis, with water buffered. "
        "Borrow ACLY 1/T, CoA midpoint 1 U and citrate 0.738 U from "
        "73.8 micromolar at 100 micromolar/U for the remaining steps."
    )
    charged: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    citrate: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    acetyl: Stock = reads_amount(U)
    keto: Stock = reads_amount(U)
    hydrolysis = parameter(1 / (U * T), nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    erase = cycle(rate=hydrolysis * enzyme * charged,
                  per_cycle=[move(1, charged, free), form(1, pi)], publish_extent=True)
    split = cycle(rate=turnover * charged * citrate / (0.738 * U + citrate)
                  * carrier / (1 * U + carrier),
                  per_cycle=[move(1, charged, free), form(1, pi), spend(1, citrate),
                             form(1, keto), move(1, carrier, acetyl)], publish_extent=True)


charged = cell.stock(cytosol, "acly_phosphohistidine_760", U)
parts: tuple[Component, ...] = (
    ChargedLyase(charged=charged, free=acly, enzyme=active, pi=phosphate_c,
                 citrate=citrate_c, carrier=coa, acetyl=donor, keto=oaa),
    Access(pool=charged).named("charged_acly_access"),
)
start: dict[Stock, Quantity] = {charged: 0 * U}
