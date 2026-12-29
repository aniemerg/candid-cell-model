"""CK1 alpha extends the PKA-primed marks on SUFU-held GLI3.

Reactome R-HSA-5610722 (release 99, Reaction, ciliary base):
p6S-GLI3:SUFU + 4 ATP -> p10S-GLI3:SUFU + 4 ADP, catalysed by CSNK1A1.
PMID 16371461 and PMID 16705181 (transfected cells, site mutants and
in vitro kinase reactions) show that PKA priming is followed by CK1
and GSK3 phosphorylation and that these serial marks are required for
beta-TrCP binding and GLI3 processing. PMID 20154143 and 21921029 are
the event's other references. No rate constant is given by them.

Enzyme and form: the cytosolic CK1 alpha pool of l12_apc_axin, which
also primes beta-catenin Ser45, read as a retained catalyst. The
substrate is the primed stock exported by l09_gli3_pka, which CK1
cannot use before PKA has acted. SUFU stays bound. Four ATP are
debited per chain, the event's count.

What distinguishes the changed form: it is the only substrate for the
GSK3 step (R-HSA-5610732) and, after it, beta-TrCP capture and
proteasomal processing to the repressor. Those steps are not built
here, so the ten-site form keeps its SUFU and accumulates. Like the
primed form it is outside the pool that l12_gli3_ift launches toward
the activator. No phosphatase is assigned.

Compare, at equal primed GLI3, the ten-site form and ATP draw as CK1
alpha varies. Implemented without execution. Illustrative, not a
prediction.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l09_gli3_pka import primed
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l12_apc_axin import ck1
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CaseinKinaseGliThree(Component):
    source = (
        "R-HSA-5610722 stoichiometry, four ATP per chain. Assumed "
        "0.25/(U U T): four sequential transfers at the 1/(U U T) "
        "CK1 alpha priming scale of l12_apc_axin, lumped into one "
        "limiting encounter as in l09_gli3_pka, so partly marked "
        "chains are not resolved. Replaceable. Mg, water and "
        "protons buffered."
    )
    kinase: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    activity = parameter(0.25 / (U * U * T), nonnegative=True)
    mark = cycle(rate=activity * kinase * primed * atp,
                 per_cycle=[move(1, primed, marked), move(4, atp, adp)], publish_extent=True)


marked = cell.stock(cytosol, "sufu_gli3_p10", U)
parts: tuple[Component, ...] = (
    CaseinKinaseGliThree(kinase=ck1, primed=primed, marked=marked, atp=atp_c,
                         adp=adp_c).named("l09b_ck1_gli3"),
)
# Marked counts one GLI3, one SUFU and ten phosphates. Add it to the GLI3
# and SUFU balances. The primed stock keeps the policy its owner published.
start: dict[Stock, Quantity] = {marked: 0 * U}
