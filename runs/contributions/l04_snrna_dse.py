"""Oct-1, Sp1 and ZNF143 fill the distal element of U1 and U2 genes.

Reactome R-HSA-6807496 (release 99, nucleoplasm): POU2F1 or POU2F2,
SP1 and ZNF143 (Staf) bind the distal sequence element (DSE) of Pol
II snRNA genes. Event references, used for direction: Yang et al.
1991 (EMBO J 10:2291, PMID 1829677), Oct-1 and Oct-2A activate U2
snRNA genes. Strom et al. 1996 (Nucleic Acids Res 24:1981, PMID
8668525), Sp1 and Oct-1 interact physically at the human U2 gene.
Schaub et al. 1997 (EMBO J 16:173, PMID 9009278), Staf enhances Pol
II and Pol III snRNA-type transcription. Murphy 1997 (Nucleic Acids
Res 25:2068, PMID 9153304), Oct-1 POU-specific domain activation in
vivo. None supplies a rate, affinity or occupancy used here.

Already present. Integrator cleavage, PHAX export and cytoplasmic
assembly start from capped extended U1 and U2 (l04_ints11), which so
far arrived only as a supplied pulse. Nuclear Sp1 is one shared pool
(l07_lrrfip1) across several promoters. Nothing made the snRNA.

Model. One effective DSE per gene cohort, for U1 and U2 only. A DSE
is occupied when one Oct-1, one Sp1 and one ZNF143 unit bind
together, and all three return on release. An occupied gene then
loads SNAPc at its proximal element in l07_snrna_pse, and that
loaded gene templates extended snRNA for the existing Integrator
step. The templates moved there with that step.

What limits. All three are needed, so the scarcest sets occupancy.
Sp1 is the contested one: PDGFA, CDH1, CDH11, CCND1, FASN, MIER1 and
KDR GC sites draw the same pool, so their demand lowers snRNA gene
output, and each occupied DSE withholds one Sp1 from them. Downstream
the Integrator, INTS5 shoulder and PHAX see the extended U1 and U2
supply. Sum vacant + occupied per gene cohort, and free + bound per
factor.

Assumed. Joint binding in one step, cooperative as PMID 8668525
suggests for Sp1 and Oct-1, with no partial states. Unoccupied genes
give no output, an upper bound on DSE dependence. The proximal
element and SNAPc are in l07_snrna_pse. Pol II recruitment is
absorbed in the template weight. POU2F2 and the other listed genes (U4, U4atac, U5, U11, U12)
are not resolved here and are unknown, not zero. Oct-1, ZNF143 and
Sp1 default to zero, so the route is silent until they are supplied.
No tested behavior is claimed.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs import accessibility as ac
from runs.contributions import l04_ints11 as cut, transcription as tx
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l07_lrrfip1 import sp1
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class DistalAssembly(Component):
    source = (
        "R-HSA-6807496, PMID 8668525, PMID 9009278. One unit of each "
        "factor per DSE. Assume a joint encounter of 1/(U³ T) on "
        "accessible genes, the usual unit scale extended to three "
        "partners, and the 2 T residence used at other promoters."
    )
    oct: Stock = reads_amount(U)
    sp: Stock = reads_amount(U)
    staf: Stock = reads_amount(U)
    vacant: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    opened: Stock = reads_amount(U)
    closed: Stock = reads_amount(U)
    association = parameter(1 / (U * U * U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    assemble = cycle(
        rate=association * oct * sp * staf * ac.recruitable.of(vacant, opened, closed),
        per_cycle=[spend(1, oct), spend(1, sp), spend(1, staf), spend(1, vacant), form(1, occupied)],
        publish_extent=True,
    )
    disperse = cycle(
        rate=release * occupied,
        per_cycle=[spend(1, occupied), form(1, oct), form(1, sp), form(1, staf), form(1, vacant)],
    )


class SnrnaTemplate(MNTTemplate):
    source = (
        "PMID 1829677, PMID 9009278, direction only. DSE-occupied genes "
        "take the small Pol II completion share of l04_mnt. The product "
        "is capped extended snRNA awaiting Integrator."
    )


oct1 = cell.stock(nucleus, "free_pou2f1", U)
znf143 = cell.stock(nucleus, "free_znf143", U)
u1_vacant, u1_bound, u2_vacant, u2_bound = sites = tuple(cell.stock(nucleus, key, U) for key in (
    "u1_dse_vacant", "u1_dse_oct1_sp1_znf143", "u2_dse_vacant", "u2_dse_oct1_sp1_znf143",
))
parts: tuple[Component, ...] = (
    *(part for label, vacant, bound in (
        ("u1", u1_vacant, u1_bound), ("u2", u2_vacant, u2_bound),
    ) for part in (
        DistalAssembly(oct=oct1, sp=sp1, staf=znf143, vacant=vacant, occupied=bound,
                       opened=ac.opened, closed=ac.closed).named(f"l04_{label}_dse_assembly"),
        # Factor release here and SNAPc loading in l07_snrna_pse both draw
        # the occupied gene. Its one policy sits here with the owner. The
        # SnrnaTemplate instances moved to l07_snrna_pse with that step.
        RemodelerAccess(pool=bound).named(f"l04_{label}_dse_occupied_access"),
    )),
    # Both gene cohorts and loss draw each factor owned here. Sp1 keeps
    # its one policy in l07_sp1.
    RemodelerAccess(pool=oct1).named("l04_free_pou2f1_access"),
    RemodelerAccess(pool=znf143).named("l04_free_znf143_access"),
    synthesis(oct1, 0 * U / T, source="Optional nuclear Oct-1 supply. Zero keeps the default cell unchanged."),
    degradation(oct1, 0.1 / T, source="Assume a 10 T free lifetime as for Sp1 in l07_sp1."),
    synthesis(znf143, 0 * U / T, source="Optional nuclear ZNF143 supply. Zero keeps the default cell unchanged."),
    degradation(znf143, 0.1 / T, source="Assume a 10 T free lifetime as for Sp1 in l07_sp1."),
)
start: dict[Stock, Quantity] = {
    oct1: 0 * U, znf143: 0 * U, u1_vacant: 0.001 * U, u1_bound: 0 * U,
    u2_vacant: 0.001 * U, u2_bound: 0 * U,
}
