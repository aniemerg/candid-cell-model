"""Q9NRI5 DISC1 and O95613 pericentrin (kendrin). Vary free DISC1 at
fixed pericentrin sites and tubulin polymer and compare polymer ends
held at the centrosome, and the pericentrin sites left for CEP290,
CEP215, CEP192 and Kizuna, which use the same sites.

PMID 18955030 (Shimizu 2008, Biochem Biophys Res Commun 377:1051,
cultured cells): the DISC1 carboxy terminus binds kendrin and is
needed for DISC1 to reach the centrosome. Overexpressing the
DISC1-binding piece of kendrin, or DISC1 without its kendrin-binding
region, impairs microtubule organization. Demonstrated: docking on
pericentrin and a need for it in the centrosomal array. Assumed:
the route by which docked DISC1 helps, written here as retention of
one polymer end per docked DISC1. Its dynein, NDEL1 and LIS1
partners are folded into that step and not resolved. As in
l12_pcnt_nin the uses of one pericentrin site exclude each other
while occupied, which is also an assumption for DISC1.

Count one pericentrin site and one DISC1 in both occupied states
and one terminal polymer equivalent only when anchored. No whole
microtubule, aster size or neuronal outcome is inferred. Hepatocyte
PCNT copies in the entry do not set the site U. Closed pulse, empty
by default, no chain turnover.
Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_pcnt_cep131 import site
from runs.contributions.l06_ift74 import polymer
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class KendrinDocking(BAF45Binding):
    source = (
        "PMID 18955030 gives the contact and its need, no rate. "
        "Borrow the pericentrin capture of l12_pcnt_nin: 1/(U T) "
        "encounter and 2 T residence, equal to CEP215 so the split "
        "of sites follows amounts."
    )


class CentrosomalEnd(BAF45Binding):
    source = (
        "Assumed route for the PMID 18955030 microtubule result. "
        "Borrow the l12_pcnt_nin end capture, 1/(U T), and its "
        "assumed 4 T end retention, set at the call below, so that "
        "a DISC1-held end and a ninein-held end differ only in "
        "which adaptor is present. DISC1 cannot leave pericentrin "
        "while it holds an end."
    )


# Owned here: free DISC1, DISC1 docked on pericentrin and the docked
# pair holding a polymer end. Pericentrin sites keep their owner and
# their one policy (core_pcnt_access in l01_kiz). Tubulin polymer
# keeps its owner. Free DISC1 and the end-holding state have one
# route out and carry no policy.
disc1, docked, anchored = states = tuple(cell.stock(cytosol, name, U) for name in (
    "cytoplasmic_free_disc1", "pcnt_disc1", "pcnt_disc1_end",
))
parts: tuple[Component, ...] = (
    KendrinDocking(scaffold=site, partner=disc1, assembled=docked).named("l01_pcnt_disc1_docking"),
    CentrosomalEnd(scaffold=docked, partner=polymer, assembled=anchored,
                   release=0.25 / T).named("l01_pcnt_disc1_end_retention"),
    Access(pool=docked).named("l01_pcnt_disc1_access"),
    # l02_ift54_disc1 holds the same free DISC1 on the lattice.
    Access(pool=disc1).named("cytoplasmic_free_disc1_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
