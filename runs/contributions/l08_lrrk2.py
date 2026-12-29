"""Q5S007 RHEA:46608. Steger et al. PMID 26824392 Fig 5,
recombinant Rab8A Thr72 phosphorylation slows Rabin8 exchange.
PPM1H reversal on phosphorylated Rab8A, doi:10.7554/eLife.50416.
Resolve the accessible GDP fraction during a short exchange pulse,
approximating slow exchange as negligible relative to dephosphorylation.

Compare PKD2 delivery for equal GDP-Rab8A, Rabin8 and preciliary
cargo with varying kinase. Include phospho-Rab in GDP and Rab totals.
ATP consumed equals phosphate still attached plus phosphate released
by this branch, for initially unmodified Rab.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l08_rabin8 import resting
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_ppm1h import Rab35Restoration, enzyme as ppm1h
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Rab8Modification(Component):
    source = (
        "Assume access to membrane-associated GDP-Rab8A before exchange. "
        "Use the PPM1H reset timescale of 1 T at 1 U kinase and ATP. "
        "Assume unsaturated substrates, buffered protons and Mg."
    )
    kinase: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    transfer = cycle(rate=activity * kinase * available * donor,
                     per_cycle=[move(1, donor, spent), move(1, available, modified)],
                     publish_extent=True)


enzyme = cell.stock(cytosol, "active_membrane_lrrk2", U)
restricted = cell.stock(cytosol, "rab8a_pt72_gdp", U)
route = Rab8Modification(kinase=enzyme, available=resting, modified=restricted,
                         donor=atp_c, spent=adp_c)
# Borrow the low substrate PPM1H rate and stoichiometry from Rab35.
reset = Rab35Restoration(enzyme=ppm1h, restricted=restricted, restored=resting,
                         phosphate=phosphate_c).named("ppm1h_rab8a")
parts: tuple[Component, ...] = (
    route, reset,
    synthesis(enzyme, 0 * U / T, source="Optional membrane kinase cohort."),
    degradation(enzyme, 0.1 / T, source="Assume 10 T active lifetime as for Rabin8."),
)
start: dict[Stock, Quantity] = {enzyme: 0 * U, restricted: 0 * U}
