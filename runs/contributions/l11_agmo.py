"""ER ether lipid cleavage competes with PAH for tetrahydrobiopterin.

Supply 1-O-hexadecyl-sn-glycerol alongside the SPR precursor. Count
one C16 chain in substrate and shared hexadecanal and one C3 unit in
substrate and free glycerol. Count oxidized cofactor separately from
the PAH carbinolamine. Oxygen follows the MAOA allocation.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l01_lipe import glycerol
from runs.contributions.l05_spr import bh4
from runs.contributions.l10_maoa import oxygen
from runs.contributions.l12_sgpl1 import aldehyde
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class EtherCleavage(Component):
    source = (
        "Q6ZNB7 RHEA:36255, PMID 20643956 coupled ALDH3A2 assay, BH4 "
        "Km 2.58 micromolar. Assume 1 U cofactor corresponds to that "
        "concentration. Do not transfer the pyrenedecyl glycerol Km to "
        "the C16 ether. doi:10.1515/pterid-2013-0004 supports immediate "
        "hemiacetal cleavage. Assume buffered water, 1 U half response "
        "for ether, dilute oxygen dependence and one turnover/T at unit "
        "oxygen and saturating partners. Allow two unit BH4 demands/T."
    )
    active: Stock = reads_amount(U)
    ether: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    gas: Stock = reads_amount(U)
    backbone: Stock = reads_amount(U)
    chain: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    access = share(reduced, capacity=limit * reduced, grant=proportional)
    _rate = activity * active * gas * ether / (ether + 1 * U) * reduced / (reduced + 1 * U)
    cleave = cycle(rate=_rate, per_cycle=[spend(1, ether), spend(1, gas),
                   move(1, reduced, oxidized), form(1, backbone), form(1, chain)], publish_extent=True)


enzyme = cell.stock(cytosol, "er_active_agmo", U)
ether = cell.stock(cytosol, "hexadecyl_sn_glycerol", U)
oxidized = cell.stock(cytosol, "quinonoid_dihydrobiopterin", U)
route = EtherCleavage(active=enzyme, ether=ether, reduced=bh4, oxidized=oxidized,
                      gas=oxygen, backbone=glycerol, chain=aldehyde)
supply = synthesis(enzyme, 0.1 * U / T, source="Assume balanced insertion at 1 U active AGMO.")
loss = degradation(enzyme, 0.1 / T, source="Borrow MAOA 10 T lifetime.")
parts: tuple[Component, ...] = (route, supply, loss)
start: dict[Stock, Quantity] = {enzyme: 1 * U, ether: 0 * U, oxidized: 0 * U}
