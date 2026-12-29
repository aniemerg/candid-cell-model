"""P07602. Does lysosomal prosaposin processing free GM2A for GM2?

PMID 9143348 supports cathepsin D cleavage with additional trimming
by other lysosomal activities. Count an unresolved set of fragments
per precursor until terminal processing. Release one A, B, C and D,
retaining other peptides as one set. PMC140876 supports dimeric
saposin B. PMID 10942779 supports facilitation of GLB1 action on
membrane GM1. Model local presentation by one dimer per lipid
without claiming extraction into the cavity. Water and pH buffered.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_gm2a import gm2
from runs.contributions.l09_gla import glb1, lysosome, sugar
from runs.contributions.l09_gm1 import Gm1Removal, lumen
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_saposin_b import saposin_b as b
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SaposinRelease(Component):
    source = (
        "Choose 1/(U T) dilute CTSD activity and 1 T grouped "
        "trimming. Assume symmetry-adjusted association consumes "
        "1 U/T of saposin B at 1 U monomer. Retain dimer after use."
    )
    protease: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    intermediate: Stock = reads_amount(U)
    a: Stock = reads_amount(U)
    b: Stock = reads_amount(U)
    c: Stock = reads_amount(U)
    d: Stock = reads_amount(U)
    rest: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    trim = parameter(1 / T, nonnegative=True)
    assembly = parameter(0.5 / (U * T), nonnegative=True)
    cut = cycle(rate=activity * protease * precursor, per_cycle=[move(1, precursor, intermediate)])
    finish = cycle(rate=trim * intermediate, per_cycle=[spend(1, intermediate), form(1, a), form(1, b),
                   form(1, c), form(1, d), form(1, rest)], publish_extent=True)
    pair = cycle(rate=assembly * b * b, per_cycle=[spend(2, b), form(1, dimer)])


class SapBPresentation(Gm1Removal):
    source = (
        "Reuse GM2A capture and half-response scales at matched "
        "carrier input. Treat GLB1 as a permissive catalyst over "
        "dilute parallel pulses without fitting carrier preferences."
    )


# Saposin B itself is not declared here. l10_saposin_b owns that pool,
# its 1 U start and its share policy; this file only fills it from
# prosaposin trimming and spends it on the dimer. Before the repair this
# file declared a second lysosome.saposin_b starting at 0 U, which no
# component filled, because nothing forms prosaposin: the dimer below had
# no monomer and the presentation downstream of it saw nothing.
protease, precursor, intermediate, a, c, d, rest, dimer, bound = states = tuple(
    cell.stock(lysosome, name, U) for name in (
        "mature_ctsd", "prosaposin", "prosaposin_intermediate_sets", "saposin_a",
        "saposin_c", "saposin_d", "psap_linker_sets", "saposin_b_dimer", "saposin_b_gm1",
    )
)
parts: tuple[Component, ...] = (
    SaposinRelease(protease=protease, precursor=precursor, intermediate=intermediate,
                   a=a, b=b, c=c, d=d, rest=rest, dimer=dimer),
    Access(pool=lumen).named("lysosomal_gm1_access"),
    # One policy for the saposin B dimer, taken by GM1 presentation below
    # and by GM3 presentation to NEU1 (l06_sapb_gm3).
    Access(pool=dimer).named("saposin_b_dimer_access"),
    SapBPresentation(lipid=lumen, carrier=dimer, bound=bound, enzyme=glb1, residual=gm2, galactose=sugar),
    synthesis(protease, 0.1 * U / T, source="Assume steady unit lysosomal CTSD delivery."),
    degradation(protease, 0.1 / T, source="Assume lysosomal 10 T mean lifetime as for AGA."),
)
# Compare GM2A availability and HexA turnover across PSAP pulses.
# One GM1 per bound unit. B no longer balances against released A: the
# monomer is l10_saposin_b's shared pool, which carries its own measured
# loss and effective supply, so 2 dimer + 2 bound counts only the part of
# it that passed through here. Whole PSAP hepatic half-life does not fix
# individual product losses.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
start[protease] = 1 * U
