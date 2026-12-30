"""Link PEMT and nuclear methyl transfer to MTR, CBS and adenosine salvage.

Compare net SAH removal with and without ADK at fixed homocysteine
demand. Each hydrolysis returns one sulfur backbone and one adenosyl
unit. Synthesis recaptures both when downstream sinks are limited.
"""
from runs.oligomerization import homomer
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l06_cbs import homocysteine
from runs.contributions.l07_kmt2a import sah
from runs.contributions.l08_ent1 import cyt as adenosine
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class ReversibleSahHydrolase(Component):
    source = (
        "P23526 RHEA:21708 PMID 10933798. PMID 1939191 bovine liver "
        "enzyme at pH 7, 25 C supports reversibility. Assume rapid "
        "nucleocytosolic exchange of the PEMT SAH cohort, distinct "
        "from the EMG1 inventory. Retain enzyme-bound NAD and buffer "
        "water. Illustrative dilute rates with synthesis favored twofold "
        "at equal unit stocks, 1/T cleavage at unit enzyme as for CBS. "
        "No thermodynamic calibration."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    nucleoside: Stock = reads_amount(U)
    sulfur: Stock = reads_amount(U)
    hydrolysis = parameter(1 / (U * T), nonnegative=True)
    condensation = parameter(2 / (U * U * T), nonnegative=True)
    split = cycle(rate=hydrolysis * enzyme * substrate,
                  per_cycle=[move(1, substrate, sulfur), form(1, nucleoside)], publish_extent=True)
    join = cycle(rate=condensation * enzyme * nucleoside * sulfur,
                 per_cycle=[move(1, sulfur, substrate), spend(1, nucleoside)], publish_extent=True)


active = cell.stock(cytosol, "active_ahcy_tetramer", U)
# AHCY forms a 4-chain enzyme. Mature AHCY counts particles.
# Scale the nominal particle supply by its number of chains.
# Route the old supply through unassembled chains. Initial mature amount
# and its loss are unchanged. The lag and subsequent yield may differ.
ahcy_assembly = homomer(
    "AHCY", cytosol, active, ((1, 1, 2), (2, 2, 4)),
    particles=True, association=2 / (U * T),
    dissociation=0.05 / T, occupancy=0 / U, loss=0.025 / T,
    source=("UniProtKB P23526 (AHCY), RHEA:21708, PMID 19177456, 28647132, 9586999. "
            "Assembly steps, precursor turnover and rates are assumed."),
)
parts: tuple[Component, ...] = (
    ReversibleSahHydrolase(enzyme=active, substrate=sah, nucleoside=adenosine, sulfur=homocysteine),
    synthesis(ahcy_assembly.chain, 4 * (0.1 * U / T), source="Assume steady supply at 1 U active tetramer."),
    degradation(active, 0.1 / T, source="Assume 10 T mean lifetime."),
)
start: dict[Stock, Quantity] = {active: 1 * U}
parts = (*parts, *ahcy_assembly.parts)
start.update(ahcy_assembly.start)
