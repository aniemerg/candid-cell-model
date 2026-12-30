"""Human cytosolic GGCT homodimer R-HSA-1247922 and RHEA:20505.

PMID 18515354, gamma-glutamyl-L-alanine Km 2 mM and specific Vmax
50.3 micromol/min/mg. Assume 1 mM per U dipeptide for the reference
substrate only. No conversion of protein mass or minutes to U or T.
Competition with GSS returns one cysteine per diverted intermediate.
OPLAH can return the glutamyl group at additional ATP expense.
"""

from runs.oligomerization import homomer
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs.contributions.l06_cth import intermediate, cysteine
from runs.contributions.l06_oplah import cyclic
from runs.contributions.l11_lat2 import alanine
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class DipeptideCyclization(Component):
    source = (
        "Assume equal turnover of competing dipeptides on the OPLAH "
        "timescale, 1/T per competent dimer. Start the unknown Cys "
        "midpoint at the Ala reference. Allow removal of two Cys "
        "dipeptide pool equivalents per T by GGCT and GSS together."
    )
    enzyme: Stock = reads_amount(U)
    gc: Stock = reads_amount(U)
    ga: Stock = reads_amount(U)
    cysteine: Stock = reads_amount(U)
    alanine: Stock = reads_amount(U)
    cyclic: Stock = reads_amount(U)
    kc = parameter(2 * U, within=(0.001, 1000))
    ka = parameter(2 * U, within=(0.001, 1000))
    turnover = parameter(1 / T, nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    access = share(gc, capacity=limit * gc, grant=proportional)
    _rate = turnover * enzyme / (1 + gc / kc + ga / ka)
    divert = cycle(rate=_rate * gc / kc,
                   per_cycle=[spend(1, gc), form(1, cyclic), form(1, cysteine)], publish_extent=True)
    release = cycle(rate=_rate * ga / ka,
                    per_cycle=[spend(1, ga), form(1, cyclic), form(1, alanine)], publish_extent=True)


active = cell.stock(cytosol, "active_ggct_dimer", U)
ga = cell.stock(cytosol, "gamma_glutamylalanine", U)
route = DipeptideCyclization(enzyme=active, gc=intermediate, ga=ga, cysteine=cysteine,
                            alanine=alanine, cyclic=cyclic)
# GGCT forms a 2-chain enzyme. Mature GGCT counts particles.
# Scale the nominal particle supply by its number of chains.
# Route the old supply through unassembled chains. Initial mature amount
# and its loss are unchanged. The lag and subsequent yield may differ.
ggct_assembly = homomer(
    "GGCT", cytosol, active, ((1, 1, 2),),
    particles=True, association=1 / (U * T),
    dissociation=0.05 / T, occupancy=0 / U, loss=0.025 / T,
    source=("UniProtKB O75223 (GGCT), RHEA:20505. "
            "Assembly steps, precursor turnover and rates are assumed."),
)
parts: tuple[Component, ...] = (
    route,
    synthesis(ggct_assembly.chain, 2 * (0.05 * U / T), source="Assume steady 0.5 U assembled enzyme as for OPLAH."),
    degradation(active, 0.1 / T, source="Borrow OPLAH lifetime of 10 T."),
)
start: dict[Stock, Quantity] = {active: 0.5 * U, ga: 0 * U}
parts = (*parts, *ggct_assembly.parts)
start.update(ggct_assembly.start)
