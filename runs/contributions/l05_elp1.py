"""O95163, Q9H9T3 and PMID 26261306. ELP1 homodimerization
supports stability and Elongator assembly. Assume the paired ELP1
scaffold captures two cofactor-ready ELP3 chains before ELP2
(PMC11105301 composition, order assumed). Protect incorporated
chains over the assembly pulse. Keep l04_elp3 mature turnover.

Replace 0.25 U of paired input in l05_elp2 with 0.5 U ELP1 and
vary ELP3 up to 0.5 U. Compare cm5U and methionine release.
Count twice each dimer for ELP1, one ELP3 in half loaded and two
of each from scaffold through active enzyme and its retirement.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs import expression_sources
from runs.contributions.l05_elp2 import scaffold
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Elp1Pair(Component):
    source = (
        "Borrow ELP2 per-site encounter scale including an assumed "
        "factor of two for empty dimers. Use 1/(U T) pairing for "
        "1/T initial chain removal at 0.5 U monomer."
    )
    elp1: Stock = reads_amount(U)
    elp3: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    half: Stock = reads_amount(U)
    both: Stock = reads_amount(U)
    join = parameter(1 / (U * T), nonnegative=True)
    binding = parameter(2 / (U * T), nonnegative=True)
    pair = cycle(rate=join * elp1 * elp1, per_cycle=[spend(2, elp1), form(1, dimer)])
    first = cycle(rate=2 * binding * dimer * elp3, per_cycle=[spend(1, elp3), move(1, dimer, half)])
    second = cycle(rate=binding * half * elp3, per_cycle=[spend(1, elp3), move(1, half, both)],
                   publish_extent=True)


elp1, elp3, dimer, half = (cell.stock(cytosol, name, U) for name in (
    "free_elp1", "free_elp3", "elp1_dimer", "elp1_dimer_one_elp3",
))
parts: tuple[Component, ...] = (
    Elp1Pair(elp1=elp1, elp3=elp3, dimer=dimer, half=half, both=scaffold),
    *(part for stock, name in ((elp1, "elp1"), (elp3, "elp3")) for part in (
        Access(pool=stock).named(name + "_chain_access"),
        synthesis(stock, 0 * U / T, source="Optional new chains for the assembly pulse."),
        degradation(stock, 0.2 / T, source="Assume twice the mature retirement rate when free."),
    )),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (elp1, elp3, dimer, half)}


# ELP3 (UniProt Q9H9T3, RHEA:61020) supplies the cytosol pool read by Elp1Pair.
# Assume effective cytosolic competence at chain release. Deliver one subunit per chain and
# leave partner requirements to the existing reaction.
# The existing zero supply becomes an empty message cohort.
expression_birth = expression_sources.replace_supply(
    parts, "ELP3", elp3, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
