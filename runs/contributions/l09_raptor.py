"""R-HSA-5673768. Gwinn et al. PMID 18439900, mammalian energy
stress and kinase assays. Represent the two conserved RAPTOR sites
as a single completed pair of marks. Assume sufficient 14-3-3 for
inhibition and use the existing alpha1-beta1-gamma2 AMPK cohort.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l05_dtd1 import amp
from runs.contributions.l06_gator import active, soluble
from runs.contributions.l10_ampk import active as ampk
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class EnergyCheckpoint(Component):
    source = (
        "Use the rapid AMP occupancy fraction of l09_ulk without "
        "retaining ligand after transfer. Assume two sequential 1 T "
        "phosphorylations at unit ATP and kinase with saturating AMP. "
        "Borrow 2 T surface residence for effective release and "
        "dephosphorylation. Recovery requires renewed Rag recruitment."
    )
    kinase: Stock = reads_amount(U)
    surface: Stock = reads_amount(U)
    inhibited: Stock = reads_amount(U)
    soluble: Stock = reads_amount(U)
    signal: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    transfer = parameter(0.5 / (U * U * T), nonnegative=True)
    reset = parameter(0.5 / T, nonnegative=True)
    inhibit = cycle(
        rate=transfer * kinase * surface * atp * signal / (signal + atp + adp + 0.5 * U),
        per_cycle=[spend(1, surface), spend(2, atp), form(1, inhibited), form(2, adp)],
    )
    return_to_cytosol = cycle(
        rate=reset * inhibited,
        per_cycle=[spend(1, inhibited), form(1, soluble), form(2, pi)],
    )


inhibited = cell.stock(cytosol, "mtorc1_double_p_raptor", U)
# Surface allocation shared with ULK docking and basal departure in l09_mtor_ulk.
parts: tuple[Component, ...] = (
    EnergyCheckpoint(kinase=ampk, surface=active, inhibited=inhibited, soluble=soluble,
                     signal=amp, atp=atp_c, adp=adp_c, pi=phosphate_c),
)
start: dict[Stock, Quantity] = {inhibited: 0 * U}
