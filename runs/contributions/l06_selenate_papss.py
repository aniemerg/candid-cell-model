"""R-HSA-2408525, selenate is converted to APSe by PAPSS1/2, and the
steps that follow it. l10_papss2 runs the same enzyme on sulfate,
through APS to PAPS, with the APS product inhibition that module
describes. Selenate is the analogue the enzyme also accepts, and
l06_selenite_gsh now reduces selenite to hydrogen selenide for the
selenoprotein arm, so this branch connects ingested selenate to that
chain instead of ending nowhere.

What limits the step: the active PAPSS2 sites and ATP, both shared with
sulfate activation, so selenate entering takes sulfurylase turns and
ATP away from PAPS and therefore from every sulfotransferase this cell
supplies. How the product is used next: adenylylated selenate is
phosphorylated to PAPSe as sulfate's APS is to PAPS, and the reduction
of PAPSe leaves selenite, which l06_selenite_gsh takes on with
glutathione to hydrogen selenide, SEPHS2 activates (l10_sephs2) and the
selenocysteine machinery uses. So selenate and sulfate compete for one
activating enzyme, and what selenate wins ends up as selenoprotein
selenium.

Reactome splits this into separate reactions; the adenylylation and the
kinase step are both here because APSe otherwise has no consumer, and
the reduction to selenite is included for the same reason, with its
reductant written as glutathione because this cell has no selenate
reductase and the pathway leaves the step unassigned.
Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, external, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l05_dtd1 import ppi
from runs.contributions.l06_cth import gsh
from runs.contributions.l06_gsr import gssg
from runs.contributions.l06_selenite_gsh import selenite
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l10_papss2 import active
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SelenateActivation(Component):
    source = (
        "R-HSA-2408525 and R-HSA-2408540 with PMID 9668121, 2537056 "
        "and 10679223 as their references, as recalled and not re-read "
        "here: the human PAPS synthases accept selenate in place of "
        "sulfate, which is why selenate inhibits sulfation. No "
        "selenate kinetics are taken from them. Borrowed from "
        "l10_papss2: the 1/T sulfurylase and kinase turnovers per "
        "available site, the 1 U ATP midpoint and the 1 U substrate "
        "midpoint, with one ATP and one pyrophosphate for the "
        "adenylylation and one ATP to ADP for the kinase step. "
        "Assumed: the same turnovers for selenate as for sulfate, with "
        "no product inhibition term for APSe, since none is reported, "
        "and a 1/(U T) glutathione-dependent reduction of PAPSe that "
        "releases selenite, one phosphate and two GSSG for the four "
        "GSH it spends. The reductase for that step is unassigned in "
        "the pathway, so both the reductant and the rate are "
        "replaceable. Water and protons buffered."
    )
    enzyme: Stock = reads_amount(U)
    selenate: Stock = reads_amount(U)
    adenylyl: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    selenite: Stock = reads_amount(U)
    thiol: Stock = reads_amount(U)
    disulfide: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    ppi: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    intake = parameter(0 * U / T, nonnegative=True)
    sulfurylase = parameter(1 / T, nonnegative=True)
    kinase = parameter(1 / T, nonnegative=True)
    reduction = parameter(1 / (U * T), nonnegative=True)
    _available = enzyme * atp / (1 * U + atp)
    enter = flow(source=external("dietary_selenate"), target=selenate, rate=intake,
                 publish_total=True)
    activate = cycle(rate=sulfurylase * _available * selenate / (1 * U + selenate),
                     per_cycle=[move(1, selenate, adenylyl), spend(1, atp), form(1, ppi)],
                     publish_extent=True)
    phosphorylate = cycle(rate=kinase * _available * adenylyl / (1 * U + adenylyl),
                          per_cycle=[move(1, adenylyl, donor), move(1, atp, adp)],
                          publish_extent=True)
    reduce_to_selenite = cycle(rate=reduction * donor * thiol,
                               per_cycle=[spend(1, donor), spend(4, thiol), form(1, selenite),
                                          form(2, disulfide), form(1, pi)],
                               publish_extent=True)


# Owned here: selenate and its two activated forms. The PAPSS2 sites keep
# their owner (l10_papss2), cytosolic GSH keeps l06_cth with the policy
# added there, GSSG keeps l06_gsr, selenite keeps l06_selenite_gsh, and
# the nucleotides and phosphate keep l10_exchange, l05_dtd1 and l10_nak.
selenate = cell.stock(cytosol, "cytosolic_selenate", U)
adenylyl = cell.stock(cytosol, "adenosine_phosphoselenate", U)
donor = cell.stock(cytosol, "phosphoadenosine_phosphoselenate", U)
parts: tuple[Component, ...] = (
    SelenateActivation(enzyme=active, selenate=selenate, adenylyl=adenylyl, donor=donor,
                       selenite=selenite, thiol=gsh, disulfide=gssg, atp=atp_c, adp=adp_c,
                       ppi=ppi, pi=phosphate_c).named("l06_selenate_papss_activation"),
    Access(pool=adenylyl).named("l06_apse_access"),
    Access(pool=donor).named("l06_papse_access"),
)
# Switch the intake on to let selenate compete with sulfate activation.
start: dict[Stock, Quantity] = {selenate: 0 * U, adenylyl: 0 * U, donor: 0 * U}
