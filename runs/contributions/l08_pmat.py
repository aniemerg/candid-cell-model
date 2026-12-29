"""Human-GEM MAR06243. Engel et al. (2004), human PMAT
heterologous transport, apparent serotonin Km 114 µM. Retain
voltage sensitivity without Na or Cl movement. Assume 10 µM/U
on both faces, giving an 11.4 U midpoint. MAR09905 proposes H+ symport.
PMC2957165, human PMAT in MDCK cells, ~3-fold serotonin uptake
at extracellular pH 6.6 vs 7.4. Model reversible external activation
without assigning an unmeasured net proton stoichiometry. Assume
1 U exchangeable bath protons at reference and a 6.31-fold amount
for the acidic case. A saturating law with 3.81 U midpoint gives
the observed ratio and preserves the reference carrier rate.
Vary bath acid supply to compare SERT and PMAT uptake. This proxy
does not resolve free pH or buffering.

Compare MAOA access and sodium demand by SERT under equal bath
pulses at different surface PMAT amounts. Track both free pools
plus HTR4- and HTR3-bound ligand before metabolic loss.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l01_htr3a import agonist
from runs.contributions.l10_mct1 import h_out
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
    acid: Stock = reads_amount(U)
    kh = parameter(3.81 * U, within=(0.001, 1000))
    turnover = parameter(1 / T, nonnegative=True)
    half = parameter(11.4 * U, within=(0.001, 1000))
    bias = parameter(0.224, nonnegative=True)
    _activation = acid / (kh + acid) * (1 + kh / (1 * U))
    _rate = turnover * _activation * carrier / (half + bath + cyt)
    enter = flow(source=bath, target=cyt, rate=_rate * bath, publish_total=True)
    leave = flow(source=cyt, target=bath, rate=_rate * bias * cyt, publish_total=True)


active = cell.stock(cytosol, "surface_slc29a4", U)
route = PmatPassage(carrier=active, bath=agonist, cyt=serotonin, acid=h_out)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0 * U / T, source="Optional prelocalized neuronal PMAT pulse."),
    degradation(active, 0.1 / T, source="Borrow OCT2 10 T surface lifetime."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
