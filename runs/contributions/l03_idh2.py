"""P48735 RHEA:19629, human matrix NADP-dependent isocitrate oxidation.

PMID 22416140 apparent Km 3.1 micromolar NADP+ and 6 micromolar
isocitrate. Retain their ratio using a common synthetic 1 U isocitrate
midpoint, without fitting absolute matrix concentrations. Human-GEM
MAR03958 permits reverse transfer using dissolved CO2. ACO2 supplies
shared D-threo-isocitrate.
IDH3 makes NADH while IDH2 returns NADPH for P5CS and FDXR.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l03_p5cs import nadp, nadph
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_idh3 import isocitrate, alpha_ketoglutarate, co2
from runs.expression_inventory import cytosol, matrix
from runs.contributions.l03_tfam_import import matrix_delivery
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MatrixNadpIsocitrate(Component):
    source = (
        "Assume buffered divalent metal and alternative occupancy. "
        "Use 1/T maximal turnover per active dimer for 0.25 U/T at "
        "unit enzyme and both midpoints, matching the GLUD1 scale."
    )
    dimer: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    gas: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    midpoint = parameter((3.1 / 6) * U, within=(0.001, 1000))
    # Use a common denominator to avoid spending the whole dimer
    # capacity twice. Preserve the forward law at absent products.
    # Unit reverse midpoints and a fourfold lower maximum are
    # illustrative, without a measured matrix equilibrium constant.
    reverse_turnover = parameter(0.25 / T, nonnegative=True)
    _i = substrate / (1 * U)
    _n = acceptor / midpoint
    _k = product / (1 * U)
    _h = reduced / (1 * U)
    _c = gas / (1 * U)
    _available = dimer / (1 + _i + _n + _i * _n + _k + _h + _c
                          + _k * _h + _k * _c + _h * _c + _k * _h * _c)
    convert = cycle(
        rate=turnover * _available * _i * _n,
        per_cycle=[spend(1, substrate), spend(1, acceptor), form(1, product),
                   form(1, reduced), form(1, gas)], publish_extent=True,
    )
    fix = cycle(
        rate=reverse_turnover * _available * _k * _h * _c,
        per_cycle=[spend(1, product), spend(1, reduced), spend(1, gas),
                   form(1, substrate), form(1, acceptor)], publish_extent=True,
    )


class Idh2Pair(Component):
    source = (
        "R-HSA-450984 human IDH2 homodimer. Assume rapid folding "
        "after matrix processing and stable assembly through catalysis. "
        "Borrow 1 T chain depletion time at 1 U from MCU pairing."
    )
    chain: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    binding = parameter(0.5 / (U * T), nonnegative=True)
    assemble = cycle(rate=binding * chain * chain,
                     per_cycle=[spend(2, chain), form(1, dimer)], publish_extent=True)


precursor = cell.stock(cytosol, "pre_idh2", U)
chain = cell.stock(matrix, "free_idh2", U)
delivery, initial = matrix_delivery("idh2", precursor, chain)
active = cell.stock(matrix, "active_idh2_dimer", U)
reaction = MatrixNadpIsocitrate(dimer=active, substrate=isocitrate, acceptor=nadp,
                                product=alpha_ketoglutarate, reduced=nadph, gas=co2)
# Each reverse event consumes C5 + C1 and one reducing equivalent,
# returning C6 for IDH3 or exchange while competing with P5CS for NADPH.
# Mathieson PMID 29449567 Data 2 row 2128 nondividing hepatocyte
# half-lives 92.974 and 102.01 h. Borrow for dimers at 10 min/T.
loss = 0.693147 / (97.492 * 6 * T)
parts: tuple[Component, ...] = (
    *delivery, Idh2Pair(chain=chain, dimer=active), reaction,
    synthesis(precursor, loss * (2 * U), source="Supply two precursors per basal dimer loss."),
    degradation(active, loss, source="Whole hepatocyte proxy above."),
    # Loss above and the SIRT5-reversible succinylation in l03b_sirt5_idh2
    # both draw on the active dimers, so the owner carries one policy.
    Access(pool=active).named("active_idh2_dimer_access"),
)
# Compare NADPH supply at matched isocitrate with other PAM cargo.
# Count chains en route plus free plus twice active and retired dimers.
start: dict[Stock, Quantity] = {**initial, precursor: 0 * U, chain: 0 * U, active: 1 * U}
