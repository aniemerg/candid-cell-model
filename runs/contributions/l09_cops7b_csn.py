"""CPX-1871. COPS7B is the limiting subunit of COP9 signalosome variant 2.

Complex Portal CPX-1871 (ECO:0005546, human): variant 2 of the COP9
signalosome is GPS1, COPS2, COPS3, COPS4, COPS5, COPS6, COPS8 and COPS7B,
with a zinc ion (CHEBI:29105). Variant 1 differs at one position only: it
carries the paralog COPS7A instead. Copy numbers in the roster are
unresolved (0).

Which component is limiting, and what competes for the same stock. Seven of
the eight subunits are shared between the two variants, so the paralog at
the COPS7 position is what decides which holoenzyme a given core becomes:
the core is common, COPS7B and COPS7A are not. This module declares one
shared core lacking COPS7 and lets the two paralogs compete for it, which is
the competing assembly the question asks for, within one component family
rather than across unrelated complexes.

What the completed assembly does in this cell. l11_ston2_csn already uses a
lumped `competent_cop9_signalosome` to deneddylate NEDD8-STON2 and so
recover the stonin that recaptures surface SYT1, returning mature NEDD8 to
the pool of l09_senp8. That pool had only an optional zero-rate pulse and no
source. Variant 2 assembled here now supplies it, so the stonin route
responds to COPS7B against COPS7A rather than to a hand-set amount, and the
zero-rate input there is removed, leaving one owner for its supply. Its
declaration, start and the first-order loss stay in l11_ston2_csn. Variant 1
is tracked in its own pool and does nothing here beyond withholding cores:
no evidence in this entry assigns it a different activity, so none is
invented.

Measured, borrowed and assumed. Measured, and not usable as an amount: the
evidence quotes a primary human hepatocyte total of about 1.4e5 COPS4
copies per cell (Niu et al., PMID 35579278, EV2 Tab3 row 8598, estimated
median of 3). That is a total for a shared subunit in another cell type,
with ploidy, compartment and active fraction unresolved and no established
map from copies to U in this model, so it is recorded here and not converted;
the core start below is the model's own illustrative 0.5 U, as used for the
other assembled cohorts, not that measurement. Borrowed: the 1/(U T)
association scale of the proteasome lid and base assemblies in l09_lp3 and
l09_base19, for want of any reported CSN assembly constant. Assumed and
replaceable: a single pooled completion step rather than the ordered
pathway, one COPS7 per core, no disassembly or paralog exchange over the
pulse, and zinc buffered rather than counted, as the roster leaves its
stoichiometry unresolved.

Both paralog pools start empty with an optional input, so no signalosome
forms in the default cell and the stonin route is as silent as the removed
zero-rate pulse left it. Compare, at a fixed 0.5 U core, assembled variant
2, variant 1, free cores, recovered STON2 and mature NEDD8 as the COPS7B
pulse varies against COPS7A. Implemented, not executed. Illustrative, not a
prediction.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l09_turnover import shared_draws
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_ston2_csn import csn
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Cops7Completion(Component):
    source = (
        "CPX-1871 and CPX-1870 differ only at the COPS7 position. Borrow "
        "the 1/(U T) association scale of the proteasome lid and base "
        "assemblies (l09_lp3, l09_base19); no CSN assembly constant is "
        "reported. One paralog per core, committed, no exchange."
    )
    core: Stock = reads_amount(U)
    paralog: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    complete = cycle(rate=association * core * paralog,
                     per_cycle=[move(1, core, assembled), spend(1, paralog)],
                     publish_extent=True)


core, cops7b, cops7a, variant1 = (cell.stock(cytosol, name, U) for name in (
    "cop9_core_without_cops7", "free_cops7b", "free_cops7a",
    "cop9_signalosome_variant_1",
))
# Variant 2 forms into the lumped competent pool of l11_ston2_csn, which keeps
# its declaration, start and loss. The core and both paralog pools are
# declared, started and shared here.
parts: tuple[Component, ...] = (
    Cops7Completion(core=core, paralog=cops7b, assembled=csn).named("l09b_csn_variant2"),
    Cops7Completion(core=core, paralog=cops7a, assembled=variant1).named("l09b_csn_variant1"),
    # Both completions spend the same cores, so the core pool carries one
    # policy, here in its owner's file.
    Access(pool=core).named("l09b_cop9_core_access"),
    *(synthesis(p, 0 * U / T, source="Optional COPS7 paralog pulse; no induction is inferred.")
      for p in (cops7b, cops7a)),
    *(degradation(p, 0.05 / T, source="Borrow the 20 T free lifetime used for the assembled "
                                      "signalosome in l11_ston2_csn. Assembled cores are "
                                      "treated as protected.")
      for p in (cops7b, cops7a)),
)
# One core plus one paralog in each assembled set. Cores are illustrative at
# 0.5 U, as for the other assembled cohorts; see the note on copy numbers.
start: dict[Stock, Quantity] = {core: 0.5 * U, cops7b: 0 * U, cops7a: 0 * U, variant1: 0 * U}

parts = (*parts, *shared_draws(cops7b, cops7a))
