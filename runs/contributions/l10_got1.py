"""More ACLY-derived OAA can divert glutamate from GCL to aspartate
for CAD. At matched Asp and AKG with low OAA, flux can instead feed MDH1.
Count Asp+OAA, AKG+Glu and Asp+Glu across either direction.
"""

from runs.oligomerization import homomer
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs import expression_sources
from runs.contributions.l01_aspg import asp
from runs.contributions.l03_bbox1 import keto
from runs.contributions.l08_glut1 import downhill
from runs.contributions.l08_vglut1 import glutamate
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_acly import oaa
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CytosolicAspartateTransfer(Component):
    source = (
        "P17174 RHEA:21827, Human-GEM MAR03829. NIST Investigation "
        "of the Equilibrium of L-aspartate + 2-oxoglutarate (1998), "
        "calculated apparent K'=0.147 at 311.15 K pH 7 ionic strength "
        "0.25 mol/kg. Assume common activity scale and competent PLP "
        "sites. Approximate dilute reversible net flux with reverse "
        "rate 1/T per site at unit substrates."
    )
    enzyme: Stock = reads_amount(U)
    aspartate: Stock = reads_amount(U)
    akg: Stock = reads_amount(U)
    glutamate: Stock = reads_amount(U)
    oaa: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    equilibrium = parameter(0.147, within=(0.001, 1000))
    _forward = equilibrium * aspartate * akg / (1 * U * U)
    _back = glutamate * oaa / (1 * U * U)
    donate = cycle(
        rate=turnover * enzyme * downhill.of(_forward, _back),
        per_cycle=[move(1, aspartate, oaa), move(1, akg, glutamate)], publish_extent=True,
    )
    accept = cycle(
        rate=turnover * enzyme * downhill.of(_back, _forward),
        per_cycle=[move(1, oaa, aspartate), move(1, glutamate, akg)], publish_extent=True,
    )


active = cell.stock(cytosol, "active_got1_sites", U)
route = CytosolicAspartateTransfer(enzyme=active, aspartate=asp, akg=keto, glutamate=glutamate, oaa=oaa)
# GOT1 forms a 2-chain enzyme. Mature GOT1 counts assembled chain equivalents.
# Route the old supply through unassembled chains. Initial mature amount
# and its loss are unchanged. The lag and subsequent yield may differ.
got1_assembly = homomer(
    "GOT1", cytosol, active, ((1, 1, 2),),
    particles=False, association=1 / (U * T),
    dissociation=0.05 / T, occupancy=0 / U, loss=0.025 / T,
    source=("UniProtKB P17174 (GOT1), RHEA:21824. "
            "Assembly steps, precursor turnover and rates are assumed."),
)
parts: tuple[Component, ...] = (
    route, 
    synthesis(got1_assembly.chain, 0.05 * U / T, source="Steady 1 U sites. Hepatocyte total 752000 copies/cell "
              "(PMID 35579278) lacks active fraction and copies/U."),
    degradation(active, 0.05 / T, source="Assume 20 T lifetime. Hepatocyte half-lives 195 and 182 h "
                "(PMID 29449567) lack hours/T mapping."),
)
start: dict[Stock, Quantity] = {active: 1 * U}


# GOT1 delivery ends at free chains. Assembly controls catalytic competence.
expression_birth = expression_sources.replace_supply(
    parts, "GOT1", got1_assembly.chain, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
parts = (*parts, *got1_assembly.parts)
start.update(got1_assembly.start)
