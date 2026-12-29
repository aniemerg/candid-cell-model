"""O14828. PMID 19158374 supports SCAMP3-dependent EGFR recycling,
multimonoubiquitylation and TSG101 association. Test a short return
before tag removal, keeping receptor tag and ligand bookkeeping exactly
as at uptake. Compare TRAK1 delivery and repeated epsin selection at
matched early receptor. Count transit in both EGFR and SCAMP3 totals.
PMID 35579278 row 2131 hepatocyte total of 192000 copies cannot
identify the modified recycling fraction.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_spry2 import sorted_cargo
from runs.contributions.l12_trak1 import early
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ScampReturn(Component):
    source = (
        "Assume one premodified SCAMP3 sorting site selects one "
        "receptor without requiring direct contact. Lump budding, "
        "return and site reuse. Borrow TRAK1 unit sorting and transit "
        "times, 1/(U T) and 1/T. Other adaptors permissive."
    )
    site: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    returning: Stock = reads_amount(U)
    surface: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    transit = parameter(1 / T, nonnegative=True)
    select = cycle(rate=capture * site * cargo,
                   per_cycle=[move(1, cargo, returning), spend(1, site)])
    recycle = cycle(rate=transit * returning,
                    per_cycle=[move(1, returning, surface), form(1, site)],
                    publish_extent=True)


active = cell.stock(cytosol, "endosomal_ub_scamp3", U)
held = cell.stock(cytosol, "scamp3_returning_ub_egfr", U)
parts: tuple[Component, ...] = (
    ScampReturn(site=active, cargo=early, returning=held, surface=sorted_cargo),
    Access(pool=active).named("endosomal_scamp3_access"),
    synthesis(active, 0 * U / T, source="Optional competent membrane cohort."),
    degradation(active, 0.1 / T, source="Assume ten transit times per idle lifetime."),
)
start: dict[Stock, Quantity] = {active: 0 * U, held: 0 * U}
