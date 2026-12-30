"""P32322 RHEA:14109, biosynthetic direction. PMID 28258219
Table 2 human PYCR1 at fixed 3.5 mM P5C, apparent dinucleotide
Km 70 micromolar NADH and 283 micromolar NADPH. With illustrative
0.1 mM/U for each matrix donor as for PYCR2 NADPH these become
0.70 and 2.83 U. The separate 1.2 mM NADPH estimate (PMID
23024808) would be 12 U. Do not average across assays.

Assume competition at one dinucleotide site and equal turnover,
borrowing PYCR2 1/T and 1 U substrate half response, not fitting
an ordered mechanism. Protons buffered. Both routes see common
P5C and supply PARS2 and PRODH. Compare ALDH4A1 availability as
the donor ratio changes. Count one donor oxidized per proline."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.bridge_supply import assemble_supply
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis
from cellmodel import move
from runs.contributions.l03_pycr2 import p5c, proline, nadh, nad, nadph, nadp


class PycrOne(Component):
    source = __doc__
    active: Stock = reads_amount(U)
    p5c: Stock = reads_amount(U)
    proline: Stock = reads_amount(U)
    nadh: Stock = reads_amount(U)
    nad: Stock = reads_amount(U)
    nadph: Stock = reads_amount(U)
    nadp: Stock = reads_amount(U)
    km_h = parameter(0.70 * U, within=(0.001, 1000))
    km_p = parameter(2.83 * U, within=(0.001, 1000))
    turnover = parameter(1 / T, nonnegative=True)
    _h = nadh / km_h
    _p = nadph / km_p
    _common = turnover * active * p5c / (1 * U + p5c) / (1 + _h + _p)
    use_h = cycle(rate=_common * _h, per_cycle=[move(1, p5c, proline), move(1, nadh, nad)],
                  publish_extent=True)
    use_p = cycle(rate=_common * _p, per_cycle=[move(1, p5c, proline), move(1, nadph, nadp)],
                  publish_extent=True)


active = cell.stock(matrix, "active_pycr1", U)
reaction = PycrOne(
    active=active,
    p5c=p5c,
    proline=proline,
    nadh=nadh,
    nad=nad,
    nadph=nadph,
    nadp=nadp,
)
parts: tuple[Component, ...] = (reaction, *(
    process for enzyme in (active,) for process in (
        synthesis(enzyme, 0.1 * U / T, source="Assume balanced supply at 1 U active enzyme."),
        degradation(enzyme, 0.1 / T, source="Assume slow loss with 10 T mean lifetime."),
    )
))
start: dict[Stock, Quantity] = {
    active: 1 * U,
}


# Human PYCR1, UniProtKB 2026_04 P32322. Combine matrix entry and maturation into one
# effective transit.
# UniProtKB P32322, RHEA:14109, reviewed subunit annotation, PMID 16730026, PMID 28258219.
# The reported organization contains 5 groups of 2 chains.
# Count 10 mature chain equivalents per completed particle. The original mature start is
# preassembled. Steps, rates and the relative yield are assumed.
pycr1_assembly, expression_birth = assemble_supply(
    parts, "PYCR1", active, matrix, ((1, 1, 2), (2, 2, 4), (2, 4, 6), (2, 6, 8), (2, 8, 10)),
    route="matrix", existing_message=True, shared=False,
    association=1 / (U * T), dissociation=0.05 / T,
    occupancy=0 / U, loss=0.025 / T,
    source="PYCR1 precursor loss is illustrative. UniProtKB P32322 supports the assembly.",
)
parts = expression_birth.parts
start.update(expression_birth.start)
