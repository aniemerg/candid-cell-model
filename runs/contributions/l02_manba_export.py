"""Human-GEM MAR07429 is l09_mannose.last. Its GlcNAc enters
HexB export but its free mannose previously stopped in the lumen.
PMC7062559 and doi:10.1111/febs.15602 motivate neutral hexose
salvage. Use effective transport without assigning a specific GLUT
or proton stoichiometry. Only model the net outward interval with
cytosolic trapping available.

Vary MANBA at matched Man-GlcNAc pulse in a GCK-positive cell.
Compare GCK ATP use and mannose-6-P available to MPI and PMM2.
Each beta cut adds one lumenal mannose and one GlcNAc. For the
l09_mannose isolated core balance add cumulative export to twice
core plus pair plus lumenal mannose. Other mannose sources can
feed this same route.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l08_gck import mannose as cyt
from runs.contributions.l08_zinc import lysosome
from runs.contributions.l09_mannose import mannose
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MannoseRecovery(Component):
    source = (
        "Assume half-maximal transport at 1 U lumenal mannose and "
        "1 U/T at unit inputs like HexB product export. Ignore return "
        "and competition with glucose during this selected pulse."
    )
    carrier: Stock = reads_amount(U)
    lumen: Stock = reads_amount(U)
    recovered: Stock = reads_amount(U)
    turnover = parameter(2 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    export = flow(source=lumen, target=recovered,
                  rate=turnover * carrier * lumen / (half + lumen), publish_total=True)


carrier = cell.stock(lysosome, "effective_mannose_export_sites", U)
parts: tuple[Component, ...] = (
    MannoseRecovery(carrier=carrier, lumen=mannose, recovered=cyt),
    synthesis(carrier, 0.1 * U / T, source="Balanced effective delivery at 1 U."),
    degradation(carrier, 0.1 / T, source="Assume 10 T lifetime as for MANBA."),
)
start: dict[Stock, Quantity] = {carrier: 1 * U}
