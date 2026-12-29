"""GSK3B completes the phosphodegron on SUFU-held GLI3.

Reactome R-HSA-5610732 (release 99, Reaction, ciliary base):
p10S-GLI3:SUFU + 3 ATP -> p13S-GLI3:SUFU + 3 ADP, catalysed by GSK3B.
PMID 16371461 and PMID 16705181 (transfected cells, site mutants and
in vitro kinase reactions) show that GSK3 sites primed by PKA and CK1
are required for beta-TrCP recruitment, GLI3 ubiquitination and
processing. No rate constant is given by them.

Enzyme and form: the eligible soluble GSK3B pool of l09_fbxo17, which
also completes the beta-catenin and SNAI1 degrons and has its own
SCF-FBXO17 loss, read as a retained catalyst. The substrate is the
ten-site stock of l09_ck1_gli3, so GSK3B cannot act before PKA and
CK1 alpha have. SUFU stays bound. Three ATP are debited per chain,
the event's count.

What distinguishes the changed form: only the thirteen-site form
carries the complete degron for beta-TrCP capture (R-HSA-5610746) and
partial proteasomal processing to the repressor (R-HSA-5610754).
Those steps are not built here, so it keeps its SUFU and accumulates.
It stays outside the pool that l12_gli3_ift launches toward the
activator. No phosphatase is assigned.

Compare, at equal ten-site GLI3, the complete degron and ATP draw as
eligible GSK3B varies, for example with SCF-FBXO17 supply. Implemented
without execution. Illustrative, not a prediction.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l09_ck1_gli3 import marked as ten_site
from runs.contributions.l09_fbxo17 import client as gsk3b
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class GskGliThree(Component):
    source = (
        "R-HSA-5610732 stoichiometry, three ATP per chain. Borrow "
        "the lumped GSK3 completion of l12_apc_axin: three "
        "sequential marks over 3 T at unit kinase, ATP and "
        "substrate, limited by one ATP-dependent transfer. Assumed "
        "and replaceable. Mg, water and protons buffered."
    )
    kinase: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    complete: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    finish = cycle(rate=activity * kinase * primed * atp / 3,
                   per_cycle=[move(1, primed, complete), move(3, atp, adp)], publish_extent=True)


degron = cell.stock(cytosol, "sufu_gli3_p13", U)
parts: tuple[Component, ...] = (
    GskGliThree(kinase=gsk3b, primed=ten_site, complete=degron, atp=atp_c,
                adp=adp_c).named("l09b_gsk3_gli3"),
)
# Degron counts one GLI3, one SUFU and thirteen phosphates. Add it to the
# GLI3 and SUFU balances.
start: dict[Stock, Quantity] = {degron: 0 * U}
