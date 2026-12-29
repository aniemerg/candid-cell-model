"""Q70EK8. PMC4659823 epithelial USP53 interaction with TJP1/2.
PMID 39587316 biochemical K63-directed en bloc removal and junction
substrates. Select MARVELD2 carrying one K63 diubiquitin as a defined
minimal chain tracer. Released dimers enter the AMSH pool. Compare
Tuba recruitment and free ubiquitin at matched junction input.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_tjp1 import docked
from runs.contributions.l09_turnover import Access
from runs.contributions.l09_ube2v1 import chain
from runs.contributions.l09_uchl3 import Deconjugation
from runs.contributions.l12_tgfb1i1 import InhibitorBinding
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class JunctionContact(InhibitorBinding):
    source = (
        "Assume one USP53 per available docked TJP1, temporarily "
        "excluding actin and other clients. Match TJP1 1/(U T) "
        "docking and 0.5/T departure. Retain one junction site."
    )


class EnBlocRemoval(Deconjugation):
    source = (
        "Assume only junction-recruited enzyme reaches this substrate. "
        "Borrow UCHL3 1/(U T) dilute cleavage with water buffered. "
        "Return one intact MARVELD2 plus both ubiquitins still linked."
    )


idle, active, tagged, recovered = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "available_usp53", "junction_tjp1_usp53", "marveld2_k63_diub", "junction_marveld2",
    )
)
parts: tuple[Component, ...] = (
    JunctionContact(inhibitor=idle, partner=docked, bound=active).named("usp53_tjp1"),
    EnBlocRemoval(enzyme=active, adduct=tagged, peptide=recovered, free=chain).named("usp53_marveld2"),
    Access(pool=idle).named("usp53_access"),
    # l09_itch_marveld2 tags junction MARVELD2 and moves the tagged form.
    Access(pool=tagged).named("marveld2_k63_diub_access"),
    Access(pool=recovered).named("junction_marveld2_access"),
    synthesis(idle, 0 * U / T, source="Optional polarized epithelial USP53 pulse."),
    degradation(idle, 0.1 / T, source="Borrow UCHL3 10 T free lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
