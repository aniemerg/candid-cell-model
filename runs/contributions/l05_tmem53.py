"""Q6P2H8 TMEM53. Envelope TMEM53 holds activated SMAD1/5/9 out of the nucleus.

Guo et al. 2021 (PMID 33824347, Nat Commun; patient cells, knockout
mice and osteoblast-lineage cultures): TMEM53 sits at the nuclear
envelope and its loss raises nuclear phosphorylated SMAD1/5/9 and BMP
target output. The reported mechanism is blocked cytoplasm-to-nucleus
translocation of the activated SMADs.

What is demonstrated is the direction and the target: less nuclear
entry of phospho-SMAD1/5/9 when TMEM53 is present. A direct TMEM53 to
SMAD contact and its stoichiometry are not established here. The
smallest material form of that result is used: a reversible held state
on the cytoplasmic face, one activated SMAD per TMEM53, competing for
one finite TMEM53 pool. It is an effective description and replaceable.

Recruited: phospho-SMAD1 (l07_smad), dual-phospho SMAD5 (l09_smad5)
and SMAD9 (l07_smad9), each from the cytosolic pool that pairs with
SMAD4 for entry. Second step affected: SMAD4-dependent trimer entry,
which is second order in activated SMAD1, then CBP recruitment and the
ID1 and HAMP promoter routes that read the nuclear trimers. Release
returns the SMAD with its phosphates.

Conditional on TMEM53 supply, empty by default. Compare nuclear
SMAD1-SMAD4 and its CBP complex at equal BMP input across TMEM53.
Illustrative, untested.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l07_smad import smad1_p
from runs.contributions.l07_smad9 import marked as smad9_p
from runs.contributions.l09_smad5 import marked as smad5_p
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class EnvelopeRetention(Component):
    source = (
        "Q6P2H8 GO:0030279 IMP, PMID 33824347. No binding constant "
        "exists. Assumed: 1/(U T) capture at unit partners and 2 T "
        "residence, equal for the three SMADs, borrowed from the "
        "reader-release scale of l07_smad. Held SMAD keeps its "
        "phosphates and is outside the trimer and phosphatase routes."
    )
    site: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    retain = cycle(rate=capture * site * cargo,
                   per_cycle=[move(1, cargo, held), spend(1, site)], publish_extent=True)
    free = cycle(rate=release * held,
                 per_cycle=[move(1, held, cargo), form(1, site)])


# Outer nuclear membrane, indexed on the cytosol ledger.
tmem53 = cell.stock(cytosol, "outer_nuclear_membrane_tmem53", U)
held = tuple(
    cell.stock(cytosol, f"tmem53_held_phospho_smad{n}", U) for n in (1, 5, 9)
)
parts: tuple[Component, ...] = (
    *(EnvelopeRetention(site=tmem53, cargo=cargo, held=state).named(f"l05b_tmem53_holds_smad{n}")
      for n, cargo, state in zip((1, 5, 9), (smad1_p, smad5_p, smad9_p), held)),
    synthesis(tmem53, 0 * U / T, source=(
        "Optional TMEM53 input. No Translation makes it. Level outside "
        "the osteoblast lineage is unknown, not zero."
    )),
    degradation(tmem53, 0.05 / T, source="Assumed 20 T lifetime of unoccupied TMEM53."),
    Access(pool=tmem53).named("l05b_tmem53_access"),
)
start: dict[Stock, Quantity] = {tmem53: 0 * U, **{s: 0 * U for s in held}}
