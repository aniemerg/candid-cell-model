"""Share cytosolic activated sulfate between estradiol and cholesterol.

R03 P49888 GO:0050294 IDA rows 289336-7. Human estrogen sulfotransferase
kinetics in PMC2913251 support half-site reactivity. Count one competent
site per assembled dimer. Track 3-O-sulfation of a finite 17beta-estradiol
cohort. Assume low substrate occupancy, negligible substrate or product
inhibition and buffered protons. No concentration calibration or signaling.

Compare cholesterol sulfate and CYP7A1 turnover at two estradiol inputs.
Each ester records one PAPS spent. Cytosolic PAP production is cumulative
transfer across the cytosolic sulfotransferases. Keep luminal PAPS separate.
"""

from runs.oligomerization import homomer
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, proportional, reads_amount, share
from runs.contributions.l10_sult2b1 import pap, paps
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class EstradiolSulfation(Component):
    source = (
        "P49888 RHEA:52372. Borrow the synthetic SULT2B1b scale of 0.5/T "
        "at unit enzyme and donor. Allocate above two donor turnovers per "
        "T in proportion to demand, with one PAP returned per transfer."
    )
    dimer: Stock = reads_amount(U)
    steroid: Stock = reads_amount(U)
    ester: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    activity = parameter(0.5 / (U * U * T), nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(donor, capacity=ceiling * donor, grant=proportional)
    convert = cycle(
        rate=activity * dimer * steroid * donor,
        per_cycle=[move(1, steroid, ester), move(1, donor, spent)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "active_sult1e1_dimer", U)
estradiol = cell.stock(cytosol, "17beta_estradiol", U)
ester = cell.stock(cytosol, "estradiol_3_sulfate", U)
transfer = EstradiolSulfation(dimer=active, steroid=estradiol, ester=ester, donor=paps, spent=pap)
# SULT1E1 forms a 2-chain enzyme. Mature SULT1E1 counts particles.
# Scale the nominal particle supply by its number of chains.
# Route the old supply through unassembled chains. Initial mature amount
# and its loss are unchanged. The lag and subsequent yield may differ.
sult1e1_assembly = homomer(
    "SULT1E1", cytosol, active, ((1, 1, 2),),
    particles=True, association=1 / (U * T),
    dissociation=0.05 / T, occupancy=0 / U, loss=0.01 / T,
    source=("UniProtKB P49888 (SULT1E1), RHEA:15973. "
            "Assembly steps, precursor turnover and rates are assumed."),
)
supply = synthesis(sult1e1_assembly.chain, 2 * (0.05 * U / T), source="Assume steady supply of assembled dimer at 1 U.")
loss = degradation(active, 0.05 / T, source="Borrow illustrative SULT2B1b lifetime of 20 T.")
parts: tuple[Component, ...] = (transfer, supply, loss)
start: dict[Stock, Quantity] = {active: 1 * U, estradiol: 0 * U, ester: 0 * U}
parts = (*parts, *sult1e1_assembly.parts)
start.update(sult1e1_assembly.start)
