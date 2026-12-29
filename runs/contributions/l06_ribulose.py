"""Human-GEM 2.2.0 MAR08726 (CC BY 4.0), RHEA:17602.
At fixed ribose input vary sorbitol. Compare ribitol phosphate
for CRPPA with ribulose phosphate for the pentose pathway.
Both routes spend one ATP per C5 trapped. Only oxidation adds
one NADH. Ignore reverse oxidation during initial kinase trapping.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions import l01_dcxr as ox, l02_fggy as kin
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_pgls import ribulose
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class RibuloseRecovery(Component):
    source = (
        "PMID 3365415 human SORD ribitol oxidation. Assign residual "
        "l01_dcxr capacity after xylitol and sorbitol with assumed "
        "xylitol half-scale for ribitol. Q96C11 reports 5.6 vs 2.4 "
        "micromol/min/mg on D-ribulose vs ribitol. Use ratio only "
        "as illustrative multiplier of dilute l02_fggy coefficient "
        "at matched unit substrates. Buffer Mg and protons."
    )
    oxidase: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    polyol: Stock = reads_amount(U)
    other: Stock = reads_amount(U)
    hexitol: Stock = reads_amount(U)
    sugar: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    ratio = parameter(5.6 / 2.4, nonnegative=True)
    _total = ox.route.oxidation * oxidase * acceptor / (ox.route.kn + acceptor)
    _remaining = _total / (1 + other / ox.route.kx + hexitol / ox.route.ks)
    oxidize = cycle(rate=_remaining * polyol / (ox.route.kx + polyol),
                    per_cycle=[move(1, polyol, sugar), move(1, acceptor, reduced)], publish_extent=True)
    trap = cycle(rate=ratio * kin.route.phosphorylation * kinase * sugar * atp,
                 per_cycle=[move(1, sugar, phosphate), move(1, atp, adp)], publish_extent=True)


free = cell.stock(cytosol, "d_ribulose", U)
parts: tuple[Component, ...] = (
    RibuloseRecovery(oxidase=ox.sord, kinase=kin.fggy, polyol=kin.ribitol, other=ox.xylitol,
                     hexitol=ox.sorbitol, sugar=free, phosphate=ribulose,
                     acceptor=ox.nad, reduced=ox.nadh, atp=kin.atp_c, adp=kin.adp_c),
    Access(pool=kin.ribitol).named("free_ribitol_access"),
)
start: dict[Stock, Quantity] = {free: 0 * U}
