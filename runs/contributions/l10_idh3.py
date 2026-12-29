"""Illustrative IDH3 pulse competing with matrix ALDH2 for oxidized NAD.

NADH disposal by respiration relieves product inhibition. Count whole
active assemblies. The IDH3A hepatocyte half-lives of 110.708 and
118.189 h (PMID 29449567 Data 2) do not resolve assembled lifetime
or map hours to T. Specific activities of partial complexes (PMID
28139779) are likewise not rates for this holoenzyme pool.

R-HSA-70965 IDH3 complex: IDH3A P50213, IDH3B O43837, IDH3G P51553.
PMIDs 28139779 and 29453450, purified human enzyme: alpha-beta and
alpha-gamma heterodimers join into the alpha2-beta-gamma unit, two
of which form the heterooctamer. The active unit is now assembled
from the three chains instead of being supplied whole. Alpha is
shared by both pairings, so beta competes with gamma for it, and
the scarcer of beta and gamma limits isocitrate oxidation. Niu
PMID 35579278 EV2 Tab3: IDH3A 3.35e5 (row 4514) and IDH3G 5.6e4
(row 4566) copies per hepatocyte, six alpha per gamma against the
two a unit needs. So gamma limits there and alpha is in excess.
No IDH3B estimate in the packet. Unknown, not zero. The free
alpha-gamma heterodimer is active in vitro (PMID 28139779). It is
given no activity here, to keep the default flux. Replaceable.
Implemented, not executed.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend,
)
from runs.contributions.l03_oxidation import nad, nadh
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import adp_m
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MatrixNADAccess(Component):
    source = "Synthetic maximum turnover per oxidized equivalent, shared in proportion to demand."
    available: Stock = reads_amount(U)
    capacity = parameter(1 / T, nonnegative=True)
    allocation = share(available, capacity=capacity * available, grant=proportional)


class IsocitrateOxidation(Component):
    source = (
        "R03 CPX-553 Description and RHEA:23632 cross-reference, mitochondrial "
        "oxidative decarboxylation activated by ADP. ECO:0000353 concerns physical "
        "interaction. Assume a matrix pool, one NADH per isocitrate, buffered "
        "protons and Mn. ADP acts without net draw. ATP inhibition omitted. "
        "doi:10.1038/s41421-020-00220-7 Table 2, purified wild-type human "
        "heterooctamer: citrate + ADP reduced isocitrate S0.5 from 3.54 to "
        "0.43 mM at similar Vmax. Borrow the ratio only. With permissive "
        "citrate assume saturating ADP response, simple substrate saturation "
        "and competitive inhibition by NADH. PMID 29453450 reports "
        "inhibition in human subcomplexes and alpha2-beta-gamma and "
        "dual occupancy in alpha-gamma. Assume unit U half scales at "
        "both sites, borrowing the mechanism for the holoenzyme. "
        "Retain 0.6/T at 1 U NAD, zero NADH and saturating substrate."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    activator: Stock = reads_amount(U)
    ketoacid: Stock = reads_amount(U)
    gas: Stock = reads_amount(U)
    activity = parameter(1.2 / T, nonnegative=True)
    sensitivity = parameter(1 / U, nonnegative=True)
    half = parameter(4 * U, within=(0.001, 1000))
    affinity_ratio = parameter(3.54 / 0.43, nonnegative=True)
    _occupancy = oxidized / (1 * U + oxidized + reduced)
    _signal = sensitivity * activator / (1 + sensitivity * reduced)
    convert = cycle(
        rate=activity * enzyme * _occupancy * substrate / (
            substrate + half * (1 + _signal)
            / (1 + affinity_ratio * _signal)
        ),
        per_cycle=[
            spend(1, substrate), spend(1, oxidized),
            form(1, reduced), form(1, ketoacid), form(1, gas),
        ],
        publish_extent=True,
    )


class SubunitAssembly(Component):
    source = (
        "Assumed. One alpha with one beta or one gamma, then one of "
        "each heterodimer per alpha2-beta-gamma unit, all at 1/(U T) "
        "and irreversible on this timescale. No measured association "
        "rates. Octamer pairing is not resolved. One active unit is "
        "one alpha2-beta-gamma."
    )
    alpha: Stock = reads_amount(U)
    beta: Stock = reads_amount(U)
    gamma: Stock = reads_amount(U)
    ab: Stock = reads_amount(U)
    ag: Stock = reads_amount(U)
    holo: Stock = reads_amount(U)
    pairing = parameter(1 / (U * T), nonnegative=True)
    joining = parameter(1 / (U * T), nonnegative=True)
    pair_beta = cycle(rate=pairing * alpha * beta,
                      per_cycle=[spend(1, alpha), spend(1, beta), form(1, ab)])
    pair_gamma = cycle(rate=pairing * alpha * gamma,
                       per_cycle=[spend(1, alpha), spend(1, gamma), form(1, ag)])
    join = cycle(rate=joining * ab * ag,
                 per_cycle=[spend(1, ab), spend(1, ag), form(1, holo)], publish_extent=True)


# The active stock counts assembled alpha2-beta-gamma units. Chain
# supplies below absorb translation, import and processing.
active = cell.stock(matrix, "active_idh3", U)
alpha, beta, gamma, ab, ag = (
    cell.stock(matrix, name, U) for name in (
        "free_idh3a", "free_idh3b", "free_idh3g", "idh3a_idh3b_dimer", "idh3a_idh3g_dimer",
    )
)
isocitrate = cell.stock(matrix, "isocitrate", U)
alpha_ketoglutarate = cell.stock(matrix, "alpha_ketoglutarate", U)
co2 = cell.stock(matrix, "co2", U)
access = MatrixNADAccess(available=nad)
idh3 = IsocitrateOxidation(
    enzyme=active, substrate=isocitrate, oxidized=nad, reduced=nadh, activator=adp_m,
    ketoacid=alpha_ketoglutarate, gas=co2,
)
parts: tuple[Component, ...] = (
    access, idh3,
    # Rest point, arithmetic in U and T. Unit loss 0.05/T at 1 U needs
    # 0.05 U/T of units. Each pairing runs at 0.05 U/T with free alpha
    # 0.5 U and free beta and gamma 0.1 U. The heterodimers rest at
    # the square root of 0.05, 0.223607 U each. Supplies: alpha two
    # per unit plus free loss, 0.1 + 0.025. Beta and gamma one per
    # unit plus free loss, 0.05 + 0.005. Replaces a direct unit supply.
    # No Translation makes these chains. Heterodimers are not retired.
    SubunitAssembly(alpha=alpha, beta=beta, gamma=gamma, ab=ab, ag=ag,
                    holo=active).named("l03b_idh3_subunit_assembly"),
    synthesis(alpha, 0.125 * U / T, source="Balance two alpha per unit and free alpha loss."),
    synthesis(beta, 0.055 * U / T, source="Balance one beta per unit and free beta loss."),
    synthesis(gamma, 0.055 * U / T, source="Balance one gamma per unit and free gamma loss."),
    *(part for chain, label in ((alpha, "idh3a"), (beta, "idh3b"), (gamma, "idh3g")) for part in (
        degradation(chain, 0.05 / T, source="Assumed 20 T mean life of an unassembled chain."),
        Access(pool=chain).named("l03b_free_" + label + "_access"),
    )),
    degradation(active, 0.05 / T, source="Assume 20 T mean lifetime, slow relative to catalysis."),
)
# A separate pulse experiment adds isocitrate. No background carbon is tracked.
start: dict[Stock, Quantity] = {
    active: 1 * U, isocitrate: 0 * U, alpha_ketoglutarate: 0 * U, co2: 0 * U,
    alpha: 0.5 * U, beta: 0.1 * U, gamma: 0.1 * U, ab: 0.223607 * U, ag: 0.223607 * U,
}
