"""Q96SL1 RHEA:76203. PMID 36456177, acidic uptake via surface-
redirected human DIRC2. Interpret extracellular face as lumen.
Km 476 µM for pyridoxine gives 0.476 U at assumed 1 mM/U. Do not
convert reported 10 nmol/min/mg to a native transporter turnover
without active surface abundance or a physical time calibration.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_pnpo import enzyme, plp
from runs.contributions.l05_catalase import cytosolic
from runs.contributions.l08_zinc import lysosome, acid, displaced
from runs.contributions.l09_phospho2 import kinase
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class VitaminSalvage(Component):
    source = (
        "Assume one H+ per exported B6 as a placeholder for unknown n "
        "and 1/T maximal export with 1 U acid half-response. Borrow "
        "PDXK EC 2.7.1.35 unit-input phosphorylation and l02_pnpo "
        "product inhibition. EC 1.4.3.5 oxidation of PNP yields peroxide "
        "without the ammonium of PMP oxidation. Assume oxygen in excess."
    )
    transporter: Stock = reads_amount(U)
    lumen: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    displaced: Stock = reads_amount(U)
    vitamin: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pnp: Stock = reads_amount(U)
    oxidase: Stock = reads_amount(U)
    plp: Stock = reads_amount(U)
    peroxide: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    phosphorylation = parameter(1 / (U * U * T), nonnegative=True)
    oxidation = parameter(1 / (U * T), nonnegative=True)
    export = cycle(
        rate=turnover * transporter * lumen / (lumen + 0.476 * U) * acid / (acid + 1 * U),
        per_cycle=[move(1, lumen, vitamin), move(1, acid, displaced)],
    )
    activate = cycle(rate=phosphorylation * kinase * vitamin * atp,
                     per_cycle=[move(1, vitamin, pnp), move(1, atp, adp)])
    oxidize = cycle(rate=oxidation * oxidase * pnp / (1 + plp / (1 * U)),
                    per_cycle=[spend(1, pnp), form(1, plp), form(1, peroxide)])


active = cell.stock(lysosome, "active_slc49a4", U)
lumen = cell.stock(lysosome, "pyridoxine", U)
vitamin = cell.stock(cytosol, "pyridoxine", U)
pnp = cell.stock(cytosol, "pyridoxine_phosphate", U)
parts: tuple[Component, ...] = (
    VitaminSalvage(transporter=active, lumen=lumen, acid=acid, displaced=displaced,
                   vitamin=vitamin, kinase=kinase, atp=atp_c, adp=adp_c, pnp=pnp,
                   oxidase=enzyme, plp=plp, peroxide=cytosolic),
    synthesis(active, 0.1 * U / T, source="Assumed mature delivery matching SLC38A9."),
    degradation(active, 0.1 / T, source="Borrow 10 T lysosomal transporter lifetime."),
)
start: dict[Stock, Quantity] = {active: 1 * U, lumen: 0 * U, vitamin: 0 * U, pnp: 0 * U}
