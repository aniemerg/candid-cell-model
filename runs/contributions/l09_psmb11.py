"""R-HSA-9907928. Human cortical thymic epithelial context only
(PMID 19289856). PMIDs 17540904 and 25033340 motivate the
PSMB9/10/11 combination. Count mature cores separately.
Keep these separate from the standard halves that supply 26S.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l09_psmg3 as core
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class InnerAssembly(Component):
    source = (
        "Assume one paired beta1i and beta2i input per licensed ring, "
        "followed by beta3-dependent PAC3:PAC4 release as for standard "
        "cores. Lump beta4 and beta5t recruitment then beta6 and beta7. "
        "Assume 1 T per stage at 1 U partners. POMP and PAC1:PAC2 "
        "remain bound. No hybrid cores or peptide preferences inferred."
    )
    ring: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    early: Stock = reads_amount(U)
    b3: Stock = reads_amount(U)
    pac: Stock = reads_amount(U)
    partial: Stock = reads_amount(U)
    b4: Stock = reads_amount(U)
    b5t: Stock = reads_amount(U)
    late: Stock = reads_amount(U)
    b6: Stock = reads_amount(U)
    b7: Stock = reads_amount(U)
    half: Stock = reads_amount(U)
    recruit = parameter(1 / (U * T), nonnegative=True)
    add = parameter(1 / (U * U * T), nonnegative=True)
    seed = cycle(rate=recruit * ring * pair,
                 per_cycle=[move(1, ring, early), spend(1, pair)])
    displace = cycle(rate=recruit * early * b3,
                     per_cycle=[move(1, early, partial), spend(1, b3), form(1, pac)])
    specialize = cycle(rate=add * partial * b4 * b5t,
                       per_cycle=[move(1, partial, late), spend(1, b4), spend(1, b5t)])
    finish = cycle(rate=add * late * b6 * b7,
                   per_cycle=[move(1, late, half), spend(1, b6), spend(1, b7)],
                   publish_extent=True)


class ThymicMaturation(Component):
    source = (
        "R-HSA-9908108. Extrapolate standard human maturation "
        "(PMID 39792683). Count two POMP equivalents lost and two "
        "PAC1:PAC2 dimers recovered per paired particle. No assertion "
        "of PAC protease activity. Use standard symmetric half-pairing "
        "and intrinsic 1/T maturation as in l09_psmg3."
    )
    half: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    mature: Stock = reads_amount(U)
    support: Stock = reads_amount(U)
    fragments: Stock = reads_amount(U)
    pairing = parameter(0.5 / (U * T), nonnegative=True)
    processing = parameter(1 / T, nonnegative=True)
    join = cycle(rate=pairing * half * half,
                 per_cycle=[spend(2, half), form(1, precursor)])
    finish = cycle(rate=processing * precursor,
                   per_cycle=[move(1, precursor, mature), form(2, support), form(2, fragments)],
                   publish_extent=True)


precursor = cell.stock(cytosol, "thymic_preholoproteasome", U)
mature = cell.stock(cytosol, "thymic_mature_20s", U)
pair, early, partial, b5t, late, half = (
    cell.stock(cytosol, "thymic_" + label, U)
    for label in ("psmb9_psmb10_kit", "early_ring", "beta3_ring", "psmb11", "beta5t_ring", "half_core")
)
parts: tuple[Component, ...] = (
    ThymicMaturation(half=half, precursor=precursor, mature=mature,
                     support=core.support, fragments=core.fragments),
    InnerAssembly(ring=core.licensed, pair=pair, early=early, b3=core.b3, pac=core.available,
                  partial=partial, b4=core.b4, b5t=b5t, late=late, b6=core.b6, b7=core.b7, half=half).named("psmb11_innerassembly"),
    *(Access(pool=s).named("inner_ring_access_" + label)
      for label, s in (("licensed", core.licensed), ("b3", core.b3), ("b4", core.b4),
                       ("b6", core.b6), ("b7", core.b7))),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (pair, early, partial, b5t, late, half, precursor, mature)}
