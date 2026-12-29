"""CORUM-8307. RagB:RagD pairs take Ragulator to dock and recruit mTORC1.

PMID 20381137 (Sancak et al. 2010, HEK-293T cells and purified proteins,
read at PMC3024592): Ragulator (LAMTOR1, LAMTOR2, LAMTOR3) copurifies
with RagB and RagD, purified RagB-RagD binds LAMTOR1 directly, and
Ragulator brings Rag dimers to lysosomes. Without it mTORC1 is not
recruited. With GTP-locked RagB, Ragulator also pulls down raptor and
mTOR. Amino acids did not change the Ragulator-Rag contact. The same
paper describes RagA/RagB and RagC/RagD as functionally redundant.

l09_rragd carried an A/B:D cohort that competed for FLCN-FNIP and did
nothing for mTORC1. Its RagD-GDP pairs now dock on the free Ragulator of
l11_arl5b, assembled from LAMTOR subunits in l08_lamtor3, and recruit
soluble mTORC1. Docking also takes Ragulator away from the RagA/B:C
cohort, which l11_rragc now scales by free Ragulator, from RagC GTP
ejection (l08_ragulator_ragc) and from ARL5B exchange. Low LAMTOR2 or
LAMTOR3 therefore limits all of these together.

Add l09_rragd dimers at 1 U and at 0.2 U Ragulator and compare docked
pairs, RagC-GDP and surface mTORC1. More D pairs add recruitment while
Ragulator is plentiful and mostly swap for C pairs when it is short.
Count Ragulator as free, docked, ubiquitinated or held elsewhere, and
RagD as GTP, FLCN-bound, GDP or docked. D pairs start at zero. The gate
in l11_rragc lowers default mTORC1 recruitment by about a tenth at 1 U
Ragulator. Implemented, not executed.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l06_gator import active, gtp, soluble
from runs.contributions.l09_rragd import resting
from runs.contributions.l11_arl5b import gef as ragulator
from runs.contributions.l11_rragc import docked
from runs.contributions.l12_tgfb1i1 import InhibitorBinding


class RagulatorDocking(InhibitorBinding):
    source = (
        "PMID 20381137 shows the direct contact, no rate. Assume one "
        "pentamer per dimer, 1/(U T) docking and 0.2/T release, tighter "
        "than the 0.5/T default because localization did not depend on "
        "amino acids. Assume only the RagD-GDP pair docks, the form that "
        "binds raptor. RagD-GTP pairs also reach lysosomes in the paper, "
        "so their share of Ragulator is left out."
    )


class DockedRecruitment(Component):
    source = (
        "Assume the 2/(U T) coefficient of l06_gator per docked pair and "
        "the RagA/B-GTP share of the 1 U reference cohort for the RagB arm, "
        "since l09_rragd does not resolve it. Equal use of RagC and RagD "
        "follows the redundancy stated in PMID 20381137. The shared "
        "allocation in l11_rragc sets the granted amount."
    )
    pairs: Stock = reads_amount(U)
    ab_gtp: Stock = reads_amount(U)
    soluble: Stock = reads_amount(U)
    surface: Stock = reads_amount(U)
    recruitment = parameter(2 / (U * U * T), nonnegative=True)
    recruit = flow(source=soluble, target=surface,
                   rate=recruitment * pairs * ab_gtp * soluble, publish_total=True)


parts: tuple[Component, ...] = (
    RagulatorDocking(inhibitor=resting, partner=ragulator, bound=docked,
                     release=0.2 / T).named("l09_ragulator_rag_bd_docking"),
    DockedRecruitment(pairs=docked, ab_gtp=gtp, soluble=soluble,
                      surface=active).named("l09_rag_bd_mtorc1_recruitment"),
)
start: dict[Stock, Quantity] = {}
