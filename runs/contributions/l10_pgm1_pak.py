"""OPM-P01133-P36871. EGF is an upstream signal, not a kinase.
At fixed glycogen breakdown compare G6PD substrate as CDC42-GTP
changes. Count both primed forms plus l10_pgm2l1 unprimed PGM1.
One ATP for the regulatory mark and none per glucose interconversion.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_pak_mypt import PakMyptMark, pak, on, atp_c, adp_c
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_pgm1 import GlucosePhosphomutation, active, g1p, g6p
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class PakPgmMark(PakMyptMark):
    source = (
        "PMID 15378030 model cell study supports direct PAK1 marking "
        "of PGM1 at Thr466 and increased activity. Use only Ser117-"
        "primed sites and assume persistence until turnover. Inherited "
        "phosphatase role holds the PGM1 target. Borrow 1 U CDC42-GTP "
        "half-response and 1/T at unit active kinase and ATP. Do not "
        "assign the EGF phosphoproteomic observation to a specific site."
    )


class MarkedPhosphomutation(GlucosePhosphomutation):
    source = (
        "Assume a 50% increase in turnover without changing binding "
        "or G6P/G1P equilibrium. Hepatocyte copies do not resolve "
        "priming or occupancy."
    )


marked = cell.stock(cytosol, "pgm1_primed_pt466", U)
parts: tuple[Component, ...] = (
    PakPgmMark(kinase=pak, switch=on, phosphatase=active, marked=marked, donor=atp_c, spent=adp_c),
    MarkedPhosphomutation(enzyme=marked, one=g1p, six=g6p, turnover=1.5 / T),
    Access(pool=active).named("primed_pgm1_access"),
    degradation(marked, 0.05 / T, source="Match primed PGM1 assumed 20 T lifetime."),
)
start: dict[Stock, Quantity] = {marked: 0 * U}
