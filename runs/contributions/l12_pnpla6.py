"""Translation-dependent hydrolysis of an ER-accessible LPC pulse.

R03 Q8IY17 rows 530852-3 (EXP, RHEA:15177). PMID 18706436 reports
lower LPC-16:0 and LPC-18:0 with elevated glycerophosphocholine in
Neuro-2a cells expressing human NTE. Follow just the terminal hydrolysis
of 1-acyl species. Keep phosphatidylcholine in other membranes separate.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import translation as tr
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class LpcHydrolysis(Component):
    source = (
        "Q8IY17, GO:0004622. Each LPC releases one glycerophosphocholine "
        "and one free fatty acid to the cytosolic ledger. Pool chain lengths, "
        "buffer water and protons. Assume unsaturated LPC and match the "
        "illustrative SGMS1 unit-input turnover of 1/T."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    head: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    cleave = cycle(
        rate=activity * enzyme * substrate,
        per_cycle=[spend(1, substrate), form(1, head), form(1, acid)], publish_extent=True,
    )


message = cell.stock(cytosol, "pnpla6_message", U)
silent = cell.stock(cytosol, "pnpla6_inactive_message", U)
engaged = cell.stock(cytosol, "pnpla6_ribosomes", U)
active = cell.stock(cytosol, "er_pnpla6_active", U)
lpc = cell.stock(cytosol, "er_lpc", U)
gpc = cell.stock(cytosol, "glycerophosphocholine", U)
acid = cell.stock(cytosol, "lpc_released_acyl_acids", U)
# Assume immediate ER insertion and maturation of completed products.
supply = tr.Translation(
    message=message, free=tr.free, engaged=engaged, product=active,
).named("translate_pnpla6")
decay = tr.MessageDecay(message=message, inactive=silent).named("pnpla6_decay")
loss = degradation(active, 0.02 / T, source="Assume slow membrane turnover as for SGMS1.")
reaction = LpcHydrolysis(enzyme=active, substrate=lpc, head=gpc, acid=acid)
parts: tuple[Component, ...] = (supply, decay, loss, reaction)
# Supply a pulse of message to compete for ribosomes with the existing
# translated cohorts. One accessible LPC unit is initially available.
start: dict[Stock, Quantity] = {
    message: 0 * U, silent: 0 * U, engaged: 0 * U, active: 0 * U,
    lpc: 1 * U, gpc: 0 * U, acid: 0 * U,
}
