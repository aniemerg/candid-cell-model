"""Q92564, PMIDs 23201271 and 26906416. Select nuclear
DCUN1D4 and CUL4B-RBX1 from the reported cullin interaction range.
Replace l09_crbn ongoing CUL4A/B supply with precursor, retaining
the initial active cohort. Count NEDD8 on both newly activated scaffolds
and its downstream assemblies until retirement. Compare DDB1
allocation and SCF activation at matched acetylated UBE2M supply.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend, form
from runs import delivery_sources
from runs.contributions.l09_crbn import cul4a, cul4b
from runs.contributions.l09_turnover import Access
from runs.contributions.l09_ube2m import loaded, free
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class CulFourActivation(Component):
    source = (
        "R-HSA-8952639. One NEDD8:AcM-UBE2M on cofactor-bound core. "
        "Assume rapid nuclear exchange, equal escape and commitment at "
        "1/T and twice DCUN1D5 capture to preserve dilute transfer scale. "
        "Keep unassisted encounters unresolved at 0.25/(U T)."
    )
    inactive: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    recruited: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    unbinding = parameter(1 / T, nonnegative=True)
    capture = parameter(2 / (U * T), nonnegative=True)
    escape = parameter(1 / T, nonnegative=True)
    assisted = parameter(1 / T, nonnegative=True)
    basal = parameter(0.25 / (U * T), nonnegative=True)
    bind = cycle(rate=binding * inactive * factor,
                 per_cycle=[move(1, inactive, recruited), spend(1, factor)])
    dissociate = cycle(rate=unbinding * recruited,
                       per_cycle=[move(1, recruited, inactive), form(1, factor)])
    dock = cycle(rate=capture * recruited * loaded,
                 per_cycle=[move(1, recruited, docked), spend(1, loaded)])
    release = cycle(rate=escape * docked,
                    per_cycle=[move(1, docked, recruited), form(1, loaded)])
    transfer = cycle(rate=assisted * docked,
                     per_cycle=[move(1, docked, active), form(1, factor), form(1, free)],
                     publish_extent=True)
    bypass = cycle(rate=basal * inactive * loaded,
                   per_cycle=[move(1, inactive, active), move(1, loaded, free)], publish_extent=True)


dock_a = cell.stock(nucleus, "dcun1d4_cul4a_ac_ube2m_nedd8", U)
dock_b = cell.stock(nucleus, "dcun1d4_cul4b_ac_ube2m_nedd8", U)
# R-HSA-8952638. Assume the two nuclear CRL4 paralogs share the
# per-site kinetics of CulFourActivation, one NEDD8 per RBX1-bound
# scaffold before DDB1 capture. Keep both initial 1 U active pools.
precursor_a = cell.stock(nucleus, "unneddylated_cul4a_rbx1", U)
held_a = cell.stock(nucleus, "dcun1d4_cul4a_rbx1", U)
precursor = cell.stock(nucleus, "unneddylated_cul4b_rbx1", U)
factor = cell.stock(nucleus, "available_dcun1d4", U)
held = cell.stock(nucleus, "dcun1d4_cul4b_rbx1", U)
parts: tuple[Component, ...] = (
    Access(pool=dock_a).named("ube2m_cul4a_access"),
    Access(pool=dock_b).named("ube2m_cul4b_access"),
    CulFourActivation(docked=dock_a, inactive=precursor_a, active=cul4a, factor=factor, recruited=held_a,
                      loaded=loaded, free=free).named("activate_cul4a"),
    Access(pool=precursor_a).named("cul4a_precursor_access"),
    Access(pool=held_a).named("dcun1d4_cul4a_held_access"),
    synthesis(precursor_a, 0.1 * U / T, source="Redirect former preactivated CUL4A input."),
    CulFourActivation(docked=dock_b, inactive=precursor, active=cul4b, factor=factor, recruited=held,
                      loaded=loaded, free=free),
    Access(pool=precursor).named("cul4b_precursor_access"),
    Access(pool=factor).named("dcun1d4_access"),
    Access(pool=held).named("dcun1d4_held_access"),
    synthesis(precursor, 0.1 * U / T, source="Redirect former preactivated CUL4B input."),
    synthesis(factor, 0.1 * U / T, source="Borrow DCUN1D5 supply for matched nuclear comparison."),
    degradation(factor, 0.1 / T, source="Assume same 10 T idle lifetime as DCUN1D5."),
)
start: dict[Stock, Quantity] = {dock_a: 0 * U, dock_b: 0 * U, precursor_a: 0 * U, held_a: 0 * U, precursor: 0 * U, factor: 1 * U, held: 0 * U}


# Human DCUN1D4 (UniProtKB Q92564, GO:0005634 nucleus, IDA) supplies CulFourActivation.
# Nuclear DCUN1D4 recognizes unneddylated cullins including CUL4B and promotes neddylation.
# Consider the unbound factor awaiting cullin engagement. PMID 23201271 and 26906416.
# Supply free DCUN1D4 before engagement with the CUL4B branch. Combine entry and attainment of
# competence in one delivery route.
# Human Protein Atlas hepatocytes, ENSG00000109184, 128.5 nCPM. The optional HEPATOCYTE
# setting uses this relative RNA input.
# Assume a mean translation time of 292/400 T from the UniProt chain length. Select DCUN1D4 in
# expression_sources.DETAILED to resolve a positive supply at its original nominal drive. A
# zero source retains an empty message cohort by default.
expression_birth = delivery_sources.replace_supply(
    parts, "DCUN1D4", factor, location="nucleus", route="entry",
    resident=True, residues=292, ncpm=128.5, precursor=False,
)
parts = expression_birth.parts
start.update(expression_birth.start)
