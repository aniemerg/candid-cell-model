"""Plexin occupancy and competition for a supplied RhoGDI-alpha cohort.

Q9ULL4 755677 (IEA), 755691 (IMP P63000). PMID 15218527 supports
Sema5A binding. PMID 20696765 reports RhoGDI-alpha recruitment and Rac1
inactivation in human cells. Select GDP-RAC1 extraction after recruitment. Competition
with GDP-RhoA is a hypothesis based on PMID 25223799, not direct
plexin regulation of RhoA or a prediction of cell movement.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l05_ggtase import membrane
from runs.contributions.l12_kalrn import inactive
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PlexinRecruitment(Component):
    source = (
        "Assume one contact ligand per receptor unit, with ligand retained "
        "until GDI leaves. Track an additional reversible extracted RhoA "
        "pool unavailable to l02_arhgap18 exchange. Equal 1/(U T) "
        "association and 0.5/T off rates isolate finite supply."
    )
    ligand: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    complex_pool: Stock = reads_amount(U)
    gdi: Stock = reads_amount(U)
    recruited: Stock = reads_amount(U)
    rho: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    # PMID 20696765. Treat release of an extracted pair as the
    # endpoint of recruitment. GDP loading precedes capture. No
    # hydrolysis assigned to GDI. Borrow RhoA exchange scales.
    rac: Stock = reads_amount(U)
    extracted: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    paired = share(complex_pool, capacity=limit * complex_pool, grant=proportional)
    recruited_access = share(recruited, capacity=limit * recruited, grant=proportional)
    on = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=on * ligand * receptor,
                 per_cycle=[spend(1, ligand), spend(1, receptor), form(1, complex_pool)])
    release = cycle(rate=off * complex_pool,
                    per_cycle=[spend(1, complex_pool), form(1, ligand), form(1, receptor)])
    recruit = cycle(rate=on * complex_pool * gdi,
                    per_cycle=[spend(1, complex_pool), spend(1, gdi), form(1, recruited)])
    return_gdi = cycle(rate=off * recruited,
                       per_cycle=[spend(1, recruited), form(1, complex_pool), form(1, gdi)])
    capture_rac = cycle(rate=on * recruited * rac,
                        per_cycle=[move(1, recruited, complex_pool), move(1, rac, extracted)],
                        publish_extent=True)
    release_rac = cycle(rate=off * extracted, per_cycle=[move(1, extracted, rac), form(1, gdi)])
    extract = cycle(rate=on * rho * gdi, per_cycle=[spend(1, rho), spend(1, gdi), form(1, held)])
    restore = cycle(rate=off * held, per_cycle=[spend(1, held), form(1, rho), form(1, gdi)])


ligand, receptor, pair, gdi, recruited, held = (
    cell.stock(cytosol, name, U) for name in
    ("contact_sema5a", "surface_plxnb3", "sema5a_plxnb3", "free_rhogdi_alpha",
     "plxnb3_gdi", "rhogdi_alpha_rhoa")
)
# Compare Kalirin exchange at matched GDI while varying contact.
# Extracted counts one GDI plus one GDP-RAC1, and no receptor.
extracted = cell.stock(cytosol, "rhogdi_alpha_rac1_gdp", U)
route = PlexinRecruitment(ligand=ligand, receptor=receptor, complex_pool=pair, gdi=gdi,
                           recruited=recruited, rho=membrane, held=held, rac=inactive, extracted=extracted)
parts: tuple[Component, ...] = (route,)
# Stable unit receptor supply with optional contact and GDI cohorts.
start: dict[Stock, Quantity] = {
    extracted: 0 * U, ligand: 0 * U, receptor: 1 * U, pair: 0 * U, gdi: 0 * U, recruited: 0 * U, held: 0 * U,
}
