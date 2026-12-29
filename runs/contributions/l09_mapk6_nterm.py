"""ERK3 is tagged at its N terminus and spends its short life on the proteasome.

R-HSA-5687081 (Reactome release 99, MAPK6/MAPK4 signaling): MAPK6 is
ubiquitinated at the N-terminal, citing PMID 12808096 (Coulombe et al. 2003)
and PMID 15226418 (Coulombe et al. 2004), where ERK3 is a short-lived
protein, its N-terminal extension carries the signal, and the modification
is not on a lysine of the body but at the terminus itself.

l01_mapk6 keeps the latent kinase, its Ser189 form and the CDK1-stabilized
pair, with first-order losses standing for all of this. Make the route
explicit: a charged UBE2D package of l09_uba1 is placed on the terminus of
the latent kinase and the shared proteasome of l09_turnover digests the
tagged form.

So the kinase that activates MK5 and reaches HSP27 now competes with the
other proteasome clients for capacity, and the ubiquitin spent here is one
the E1 and E2 routes have to supply. The MAPK6 cohort is optional and starts
at zero, so the default cell is unchanged, and the first-order loss in
l01_mapk6 now stands for the routes that need no ligase.

No ligase is named in those papers, so the transfer is written as an
effective step with a charged donor and the E3 absorbed in the coefficient.
The mitotically stabilized form is left alone, since the papers assign the
short life to the free kinase. Implemented, not exercised.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_mapk6 import latent
from runs.contributions.l08_pex5l_tag import e2
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_turnover import Access, Process, free
from runs.contributions.l09_uba1 import charged
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class TerminalTagging(Component):
    source = (
        "R-HSA-5687081 with PMIDs 12808096 and 15226418 for the site and the "
        "short life. No rate or ligase is reported. Assume 1/(U T) transfer "
        "at unit charged donor, the scale this cell uses for such steps, so "
        "at unit donor the tagging matches the 0.1/T effective loss that "
        "l01_mapk6 assumed, and one package stands for the whole chain."
    )
    kinase: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    discharged: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    transfer = parameter(1 / (U * T), nonnegative=True)
    tag = cycle(rate=transfer * kinase * donor,
                per_cycle=[move(1, kinase, tagged), move(1, donor, discharged)],
                publish_extent=True)


tagged, busy, products = (
    cell.stock(cytosol, name, U) for name in (
        "n_terminal_ub_mapk6", "proteasome_mapk6", "mapk6_peptide_equivalents",
    )
)
# The latent kinase, the charged donor, the discharged E2 and the proteasome
# capacity keep their declarations, starting amounts and policies with their
# owners, l01_mapk6, l09_uba1, l08_pex5l_tag and l09_turnover.
parts: tuple[Component, ...] = (
    TerminalTagging(kinase=latent, donor=charged, discharged=e2,
                    tagged=tagged).named("l09_mapk6_n_terminal_tagging"),
    Delivery(extracted=tagged, available=free, occupied=busy).named("l09_deliver_mapk6"),
    Process(bound=busy, free=free, products=products).named("l09_process_mapk6"),
    Access(pool=tagged).named("l09_n_terminal_ub_mapk6_access"),
)
# Each tagged or proteasome-bound unit counts one MAPK6 with its ubiquitin
# package until the peptides are counted.
start: dict[Stock, Quantity] = {s: 0 * U for s in (tagged, busy, products)}
