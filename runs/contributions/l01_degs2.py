"""One ER dihydroceramide cohort supplies two DEGS2 product classes.

Count conventional ceramide in the existing ER pool, Golgi pool and
sphingomyelin. Keep phytoceramide separate. Compare CERT delivery at
fixed substrate while varying hydroxylation fraction. A mixed cohort
does not resolve chain-dependent CERT specificity.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, proportional, reads_amount, share
from runs.contributions.l12_osbp import er
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class CeramidePartition(Component):
    source = (
        "Q6QHC5 rows 492668 and 492671 (EXP), RHEA:46544 and 46364. "
        "PMID 36907437 human cell lipid profiles support greater relative "
        "hydroxylation for very long acyl chains. Treat product allocation "
        "as a cohort parameter. Start at equal partition for sensitivity, "
        "without claiming a measured yield. Buffer oxygen, reduced cytochrome "
        "b5 and protons. Balance lipid molecules only."
    )
    enzyme: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    conventional: Stock = reads_amount(U)
    phyto: Stock = reads_amount(U)
    # Match the synthetic unit-input SGMS1 turnover. Cap combined demand
    # at twice that reference while preserving the branch fractions.
    hydroxyl_fraction = parameter(0.5, within=(0, 1))
    rate_constant = parameter(1 / (U * T), nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(donor, capacity=ceiling * donor, grant=proportional)
    _total = rate_constant * enzyme * donor
    desaturate = flow(
        source=donor, target=conventional, rate=_total * (1 - hydroxyl_fraction), publish_total=True,
    )
    hydroxylate = flow(source=donor, target=phyto, rate=_total * hydroxyl_fraction, publish_total=True)


active = cell.stock(cytosol, "er_active_degs2", U)
donor = cell.stock(cytosol, "er_dihydroceramide", U)
phyto = cell.stock(cytosol, "er_phytoceramide", U)
partition = CeramidePartition(enzyme=active, donor=donor, conventional=er, phyto=phyto)
supply = synthesis(active, 0.02 * U / T, source="Assume steady insertion at 1 U active enzyme.")
loss = degradation(active, 0.02 / T, source="Borrow the illustrative SGMS1 lifetime of 50 T.")
parts: tuple[Component, ...] = (partition, supply, loss)
start: dict[Stock, Quantity] = {active: 1 * U, donor: 0 * U, phyto: 0 * U}
