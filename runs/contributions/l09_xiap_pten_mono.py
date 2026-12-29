"""R-HSA-6807106. One ubiquitin on PTEN sends it to the nucleus.

PMID 17218261 (Trotman et al. 2007, abstract read): two lysines of PTEN
are the major monoubiquitination sites and are needed for its import,
nuclear PTEN is stable, and polyubiquitination instead leads to its loss
in the cytoplasm, so one modification splits protection from degradation.
PMID 19473982 (Van Themsche et al. 2009, abstract read): fibroblasts from
XIAP-null mice hold more PTEN with less mono- and less polyubiquitinated
PTEN and less nuclear PTEN than wild-type, and purified XIAP ubiquitinates
PTEN directly, so XIAP is an E3 for PTEN that sets its amount and where it
sits.

The cell had the two ends of this and not the reaction. l09_usp7 takes
nuclear monoubiquitinated PTEN, removes the ubiquitin and returns PTEN to
the cytosolic pool of l05_frk, with export lumped into the cleavage; that
nuclear pool had no source and could only be supplied by hand.
l09_stub1_pten adds the three-ubiquitin route on the same cytosolic PTEN
and says in its own text that XIAP has no pool and is not resolved.

This declares the optional cytosolic XIAP cohort and the reaction. XIAP
docks one PTEN, takes one ubiquitin from the charged UBE2D pool of
l09_uba1 and releases monoubiquitinated PTEN into the nuclear stock of
l09_usp7, so the import that the first paper shows the mark is needed for
is lumped into the transfer, as the export is lumped into the removal. The
loop is then closed: XIAP writes the mark, USP7 takes it off, and PTEN
comes back to the cytosol with its ubiquitin returned.

How the amount available changes and who sees it. Cytosolic PTEN is now
split three ways, between hydrolysing PIP3 in l05_frk, the STUB1 chain that
withdraws it for the proteasome, and this mark that moves it out of the
cytosol but keeps it intact. PIP3 and the AKT steps downstream see the
difference, and so does the inositol route of l10_ipmk_five. Charged UBE2D
is shared with STUB1's clients and the other RING routes here, so a PTEN
load competes with them. Released partners: XIAP returns at transfer and
is protected from its free loss while docked, and the discharged E2 goes
back to the free UBE2D pool.

Not resolved: which of the two lysines carries the mark, the import
machinery itself, whether XIAP or NEDD4-1 does this in a given cell, and
any effect of the FRK mark on Tyr336. NEDD4-1 stays folded into the
first-order PTEN loss of l05_frk, as that file states, so no second route
is added for it.

XIAP starts at zero, so the default cell is unchanged and the nuclear pool
still needs a pulse unless XIAP is supplied. Compare PIP3, nuclear and
cytosolic PTEN and STUB1 output as XIAP varies. Count a docked complex as
one PTEN and one XIAP, and the nuclear form as one PTEN and one ubiquitin.
Implemented, not executed.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend,
)
from runs.contributions.l06_mir137 import protein
from runs.contributions.l08_pex5l_tag import e2
from runs.contributions.l09_turnover import Access
from runs.contributions.l09_uba1 import charged
from runs.contributions.l09_usp7 import pten_ub
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class XiapMonoTag(Component):
    source = (
        "R-HSA-6807106, PMID 19473982 for the ligase and PMID 17218261 for "
        "what the single mark does; neither gives a rate, a site assignment "
        "this cell could use or an affinity. Follow the l09_stub1_pten "
        "contact step for step, 1 T docking at unit ligase, 2 T escape "
        "returning both partners and transfer at 1/(U T) with the ligase "
        "released, and change only the count: one charged UBE2D instead of "
        "three, which is what makes this the monoubiquitination reaction. "
        "The stoichiometry is the reaction's, the rates are assumed. "
        "Nuclear entry after the mark is taken as fast, mirroring the "
        "lumped export in l09_usp7."
    )
    ligase: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    docking = parameter(1 / (U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    transfer = parameter(1 / (U * T), nonnegative=True)
    dock = cycle(rate=docking * ligase * client,
                 per_cycle=[move(1, client, held), spend(1, ligase)])
    undock = cycle(rate=escape * held,
                   per_cycle=[move(1, held, client), form(1, ligase)])
    tag = cycle(rate=transfer * held * donor,
                per_cycle=[move(1, held, tagged), move(1, donor, spent), form(1, ligase)],
                publish_extent=True)


active = cell.stock(cytosol, "active_xiap", U)
held = cell.stock(cytosol, "xiap_pten", U)
# Cytosolic PTEN, charged and free UBE2D and the nuclear monoUb-PTEN pool
# all keep the declarations and policies of their own files.
parts: tuple[Component, ...] = (
    XiapMonoTag(ligase=active, client=protein, held=held, donor=charged, spent=e2,
                tagged=pten_ub).named("l09_xiap_pten_mono"),
    Access(pool=held).named("l09_xiap_pten_access"),
    Access(pool=active).named("l09_active_xiap_access"),
    synthesis(active, 0 * U / T, source="Optional cytosolic XIAP cohort."),
    degradation(active, 0.1 / T, source="Borrow the 10 T free STUB1 lifetime of l02_dnaja2."),
)
start: dict[Stock, Quantity] = {active: 0 * U, held: 0 * U}
