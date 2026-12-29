"""Q0VAK6. Vary skeletal LMOD3 at matched N-RAP and ATP.

Follow N-RAP occupancy and substrate for slow troponin decoration.
Each nucleus adds three ACTA1 with retained ADP and releases three
phosphates. ATP loading and nucleotide exchange remain in l12_acta1.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l12_acta1 import loaded, retained
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SkeletalNucleation(Component):
    source = (
        "PMID 25250574 LMOD3 thin filament localization and in vitro "
        "nucleating activity. Assume effective trimer nucleus, rapid "
        "factor release and hydrolysis as for N-RAP incorporation. "
        "Use three independent 1 U occupancy scales, maximum 1/T per "
        "available factor, comparable to unit-input N-RAP assembly. "
        "No inferred count of LMOD3 binding sites. Water buffered."
    )
    factor: Stock = reads_amount(U)
    atp_actin: Stock = reads_amount(U)
    adp_polymer: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    _availability = atp_actin / (atp_actin + 1 * U)
    seed = cycle(rate=turnover * factor * _availability * _availability * _availability,
                 per_cycle=[move(3, atp_actin, adp_polymer), form(3, pi)], publish_extent=True)


factor = cell.stock(cytosol, "available_lmod3", U)
parts: tuple[Component, ...] = (
    SkeletalNucleation(factor=factor, atp_actin=loaded, adp_polymer=retained, pi=phosphate_c),
    Access(pool=loaded).named("acta1_atp_access"),
    # The client pool gained a second consumer: l01b_klhl40_lmod3 holds
    # LMOD3 in a KLHL40 complex that this loss does not reach. The
    # ceiling is declared once here in the owner's file, so retirement
    # and that capture share the pool.
    Access(pool=factor).named("available_lmod3_access"),
    synthesis(factor, 0 * U / T, source="Conditional skeletal muscle LMOD3 pulse."),
    degradation(factor, 0.05 / T, source="Assume 20 T persistence relative to scaffold release."),
)
start: dict[Stock, Quantity] = {factor: 0 * U}
