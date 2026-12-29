"""R-HSA-1650808. Which P4H pool gains active tetramers when PDI is scarce?

PMIDs 11134056, 9211872 and JBC PII S0021925822010572 support
PDI beta-subunit recruitment and alpha homodimerization. Select
alpha I and II, not mixed alpha pairs. Account only for extra ER
alpha chains supplied beyond steady replacement of mature complexes
in l02_p4ha1 and l02_p4ha2. No P4HA3 assignment to type I collagen.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l02_ero1b import reduced, oxidized
from runs.contributions.l02_p4ha1 import active as first
from runs.contributions.l02_p4ha2 import active as second
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class HydroxylaseAssembly(Component):
    source = (
        "Assume either free PDI redox form can enter a productive "
        "alpha-beta intermediate, then pair two identical alpha types. "
        "Choose 1 T encounters at unit input with symmetry correction "
        "for pairing. Share free PDI via l02_p4hb. Collapse redox "
        "identity after entry. Ignore failed intermediate dissociation."
    )
    alpha: Stock = reads_amount(U)
    red: Stock = reads_amount(U)
    ox: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    assemble = parameter(1 / (U * T), nonnegative=True)
    limit = parameter(3 / T, nonnegative=True)
    access = share(alpha, capacity=limit * alpha, grant=proportional)
    bind_red = cycle(rate=capture * alpha * red,
                     per_cycle=[move(1, alpha, pair), spend(1, red)])
    bind_ox = cycle(rate=capture * alpha * ox,
                    per_cycle=[move(1, alpha, pair), spend(1, ox)])
    finish = cycle(rate=assemble * pair * pair / 2,
                   per_cycle=[spend(2, pair), form(1, active)], publish_extent=True)


parts: tuple[Component, ...] = ()
start: dict[Stock, Quantity] = {}
for label, holo in (("p4ha1", first), ("p4ha2", second)):
    alpha = cell.stock(cytosol, "er_extra_" + label, U)
    pair = cell.stock(cytosol, "er_" + label + "_p4hb_pair", U)
    start[alpha] = start[pair] = 0 * U
    parts += (
        HydroxylaseAssembly(alpha=alpha, red=reduced, ox=oxidized,
                            pair=pair, active=holo).named(label + "_assembly"),
        synthesis(alpha, 0 * U / T, source="Incremental ER alpha input pulse only."),
        degradation(alpha, 0.5 / T, source="Assume unpaired chain lifetime of two encounter times."),
    )
# Compare type I 4-Hyp delivery to P3H1 and type X PDI access at equal
# incremental alpha doses. Count one PDI per pair and two per active
# tetramer including baseline mature supply and whole-tetramer loss.
# PMID 29449567 hepatocyte gene-level hours cannot calibrate these
# pool-specific lifetimes in T.
