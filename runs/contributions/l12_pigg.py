"""ER membrane GPI ethanolamine phosphate transfer to mannose two.

R03 CPX-2677 Description and Complex properties, Q07326(0), Q5H8A4(0)
leave multiplicities unresolved. PMID 25074286 describes functional
PIGF-PIGG heterodimers. Assume each newly translated PIGG acquires one
available PIGF and enters the ER membrane without delay. Loss removes
that active unit. ER pools follow the common cytosol ledger convention.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import translation as tr
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class SecondMannoseTransfer(Component):
    source = (
        "CPX-2677 and Reactome R-HSA-162710. Start after modification of "
        "mannose three. One diacyl phosphatidylethanolamine donates its "
        "phosphoethanolamine per acceptor, leaving diacylglycerol. Assume "
        "accessible luminal donor distinct from phagophore lipid. Use a "
        "low-substrate approximation with initial demand 0.5 U/T at unit "
        "amounts, half the common translation completion scale. No claim "
        "that this modification is obligatory for every anchor."
    )
    enzyme: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    dag: Stock = reads_amount(U)
    transfer = parameter(0.5 / (U * U * T), nonnegative=True)
    modify = cycle(
        rate=transfer * enzyme * donor * acceptor,
        per_cycle=[spend(1, donor), spend(1, acceptor), form(1, modified), form(1, dag)],
        publish_extent=True,
    )


message = cell.stock(cytosol, "pigg_message", U)
silent = cell.stock(cytosol, "pigg_silent_message", U)
engaged = cell.stock(cytosol, "pigg_ribosomes", U)
enzyme = cell.stock(cytosol, "er_pigg_pigf_active", U)
donor = cell.stock(cytosol, "er_luminal_diacyl_pe", U)
acceptor = cell.stock(cytosol, "gpi_after_mannose3_etnp", U)
modified = cell.stock(cytosol, "gpi_after_mannose2_etnp", U)
dag = cell.stock(cytosol, "er_diacylglycerol", U)
supply = tr.Translation(
    message=message, free=tr.free, engaged=engaged, product=enzyme,
).named("translate_pigg")
decay = tr.MessageDecay(message=message, inactive=silent).named("pigg_decay")
loss = degradation(enzyme, 0.1 / T, source="Assume stabilized complex lifetime of 10 T.")
transferase = SecondMannoseTransfer(
    enzyme=enzyme, donor=donor, acceptor=acceptor, modified=modified, dag=dag,
)
# One policy for the ER luminal PE donor, spent by this transfer and by
# the SAMD8 ceramide phosphoethanolamine route (l06_samd8).
parts: tuple[Component, ...] = (
    supply, decay, loss, transferase,
    Access(pool=donor).named("er_luminal_diacyl_pe_access"),
)
# Supply a message pulse to draw on shared ribosomes and convert the
# initial equivalent amounts of GPI precursor and ER donor.
start: dict[Stock, Quantity] = {
    message: 0 * U, silent: 0 * U, engaged: 0 * U, enzyme: 0 * U, donor: 1 * U,
    acceptor: 1 * U, modified: 0 * U, dag: 0 * U,
}
