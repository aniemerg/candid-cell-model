"""Human-GEM MAR06243. Engel et al. (2004), human PMAT
heterologous transport, apparent serotonin Km 114 µM. Retain
voltage sensitivity without Na or Cl movement. Assume 10 µM/U
on both faces, giving an 11.4 U midpoint. Use one pH condition.

Compare MAOA access and sodium demand by SERT under equal bath
pulses at different surface PMAT amounts. Track both free pools
plus HTR4- and HTR3-bound ligand before metabolic loss.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l01_htr3a import agonist
from runs.contributions.l10_maoa import serotonin
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PmatPassage(Component):
    source = (
        "Assume symmetric binding at equal effective volumes and "
        "1/T maximal uptake as for SERT. Represent reversal of "
        "monocation transport with efflux weight exp(F V/RT) "
        "at -40 mV, 310 K as for OCT2. Ignore competing monoamines."
    )
    carrier: Stock = reads_amount(U)
    bath: Stock = reads_amount(U)
    cyt: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    half = parameter(11.4 * U, within=(0.001, 1000))
    bias = parameter(0.224, nonnegative=True)
    _rate = turnover * carrier / (half + bath + cyt)
    enter = flow(source=bath, target=cyt, rate=_rate * bath, publish_total=True)
    leave = flow(source=cyt, target=bath, rate=_rate * bias * cyt, publish_total=True)


active = cell.stock(cytosol, "surface_slc29a4", U)
route = PmatPassage(carrier=active, bath=agonist, cyt=serotonin)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0 * U / T, source="Optional prelocalized neuronal PMAT pulse."),
    degradation(active, 0.1 / T, source="Borrow OCT2 10 T surface lifetime."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
