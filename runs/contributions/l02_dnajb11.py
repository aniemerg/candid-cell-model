"""Q9UBS4 DNAJB11 (ERdj3). Which ER client waits on this J protein,
and where does the client go when BiP is not there to take it?

PMID 15525676 (Ig heavy and light chains, VSV-G ts045): ERdj3 binds
unfolded substrates directly, leaves before folding completes while
BiP stays, and a mutant that cannot stimulate the BiP ATPase stays
on substrate, so BiP engagement triggers ERdj3 release. PMID 25361606
(HEK293): UPR activation upregulates and secretes ERdj3, and ERdj3
co-secretes with destabilized clients in a stable complex when ER
chaperoning capacity is overwhelmed.

Client: the shared exposed ER cohort that l05_ficd offers to BiP and
l02_dnajc3 to P58. ERdj3 holds it out of the UGGT2 pool, then hands
it to available BiP with one ATP hydrolysis and returns to the free
pool. Held complex that finds no BiP can instead leave the cell
with its ERdj3. Exit is a conditional stress input at zero. Vary
free BiP at fixed client and positive exit and compare co-secreted
complex with reglucosylation and with the DNAJC3 route.

Count ERdj3 across free, held, secreted and co-secreted forms and
the client across open, both J-protein holds, BiP-bound and
co-secreted forms. Extracellular chaperoning is not modeled.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l02_dnajc3 import P58Transfer
from runs.contributions.l05_ficd import adp_er, atp_er, bip, bound, client
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ERdj3Transfer(P58Transfer):
    source = (
        "PMID 15525676 order of binding. Borrow the DNAJC3 unit "
        "encounter, 5 T spontaneous escape and 1/(U U T) handoff so "
        "the two J proteins compete at equal effective rates. One "
        "ATP is hydrolysed per handoff on the shared ER nucleotide "
        "pools. No rate was measured in these units. Tetramer state "
        "and SDF2L1 partners are not resolved."
    )


class StressExit(Component):
    source = (
        "PMID 25361606. One first-order hazard lumps ER export, "
        "Golgi transit and release, assumed equal for free and "
        "client-bound ERdj3. Default zero: the hepatocyte half-life "
        "below bounds any basal exit under 0.00063/T on the same "
        "mapping. Raise it for a UPR setting. Coat use is implicit."
    )
    free: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    outside_complex: Stock = reads_amount(U)
    exit = parameter(0 / T, nonnegative=True)
    secrete = flow(source=free, target=outside, rate=exit * free, publish_total=True)
    cosecrete = flow(source=held, target=outside_complex, rate=exit * held, publish_total=True)


free, held, outside, outside_complex = states = tuple(cell.stock(cytosol, name, U) for name in (
    "er_available_dnajb11", "er_dnajb11_uggt2_client",
    "secreted_dnajb11", "secreted_dnajb11_client",
))
# Mathieson PMID 29449567 Data 2 row 1270, non-dividing primary human
# hepatocytes, total DNAJB11 196.261 and 174.785 h. Gene-level match,
# total protein. Apply the mean to the free pool only on the 10 min/T
# sensitivity mapping l02_dnajc3 borrows, about threefold slower loss
# than DNAJC3. This is a proxy, not a measured free-pool lifetime.
loss = 0.693147 / (185.523 * 6)
parts: tuple[Component, ...] = (
    Access(pool=free).named("l02_dnajb11_free_access"),
    Access(pool=held).named("l02_dnajb11_bound_access"),
    ERdj3Transfer(free=free, open_client=client, held=held, acceptor=bip,
                  accepted=bound, atp=atp_er, adp=adp_er).named("l02_dnajb11_transfer"),
    StressExit(free=free, held=held, outside=outside,
               outside_complex=outside_complex).named("l02_dnajb11_exit"),
    synthesis(free, loss * U / T, source="Assume balanced ER input at unit free stock, exit off."),
    degradation(free, loss / T, source="Hepatocyte proxy as above."),
)
start: dict[Stock, Quantity] = {free: 1 * U, held: 0 * U, outside: 0 * U, outside_complex: 0 * U}
