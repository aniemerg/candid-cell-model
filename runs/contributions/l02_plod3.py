"""O60568 RHEA:16569. Hydroxylate a lysine before P3H2 acts on proline.

R-HSA-8948232. Resolve product release from free LH3 or LH1 after
hydroxylation, assuming a 0.5 T residence as for COLGALT. Count one
enzyme and one chain equivalent per post-catalytic complex. Retention
withholds LH3 from UDP-glucose loading and LH1 from SC65. Only free
hydroxylysine-bearing chains are eligible for galactosylation.

PMIDs 11956192, 9724729 report apparent 2-oxoglutarate Km 100 µM
for lysyl hydroxylation. The UDP-galactose value describes a different
activity. See doi:10.1038/s41467-025-57768-9 for distinct collagen
modification activities. Select an optional exposed lysine per early
alpha5(IV) equivalent. Ordering relative to P3H2 is illustrative.
Hydroxylated chains pass through l02_colgalt1 before the nascent pool.
Follow lysine outcome by extent
without imposing a requirement on alpha345 or alpha556 assembly.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l03_bbox1 import gas, keto, succinate
from runs.contributions.l03_collagen_iv import collagen
from runs.contributions.l08_p3h2 import nascent
from runs.contributions.l10_maoa import oxygen
from runs.contributions.l09_turnover import Access
from runs.protein_turnover import degradation, synthesis


class Plod3Hydroxylation(Component):
    source = (
        "Assume 1 U half scale without concentration conversion. "
        "Match P3H2 0.5/T hazard at unit inputs and equal escape rate. "
        "Assume rapid ER cosubstrate exchange and holoenzyme input. "
        "Ascorbate maintenance and proton exchange buffered."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    post: Stock = reads_amount(U)
    hyl: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    oxygen: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    gas: Stock = reads_amount(U)
    half = parameter(1 * U, within=(0.001, 1000))
    activity = parameter(1 / (U * U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    release = parameter(2 / T, nonnegative=True)
    hydroxylate = cycle(
        rate=activity * enzyme * substrate * oxygen * donor / (half + donor),
        per_cycle=[move(1, substrate, post), spend(1, enzyme), move(1, donor, acid),
                   spend(1, oxygen), form(1, gas)],
        publish_extent=True,
    )
    separate = cycle(rate=release * post,
                     per_cycle=[move(1, post, hyl), form(1, enzyme)], publish_extent=True)
    bypass = flow(source=substrate, target=ready, rate=escape * substrate, publish_total=True)


class LH3IronLoading(Component):
    source = (
        "R-HSA-1981148 and human LH3 structure PDB 6FXR. Load one "
        "catalytic Fe(II) per protomer of a folded ER dimer. Omit the "
        "additional inhibitory site (doi:10.3389/fmolb.2022.876352). "
        "Assume equivalent independent encounters of 1/(U T) "
        "with statistical multiplicity and retention until turnover."
    )
    apo: Stock = reads_amount(U)
    one: Stock = reads_amount(U)
    iron: Stock = reads_amount(U)
    holo: Stock = reads_amount(U)
    encounter = parameter(1 / (U * T), nonnegative=True)
    first = cycle(rate=2 * encounter * apo * iron,
                  per_cycle=[move(1, apo, one), spend(1, iron)])
    second = cycle(rate=encounter * one * iron,
                   per_cycle=[move(1, one, holo), spend(1, iron)], publish_extent=True)


# Count one dimer per active, post and LH3 nucleotide-bound unit.
# Model the fully matured cohort entering both activities, leaving
# glycosylation by iron-poor forms unresolved. Local ER Fe(II) input
# is a finite pulse, without an assumed transporter. Count two ions
# per retired holoenzyme outside the boundary. Vary iron at fixed
# apo delivery and compare Hyl production and UDP-glucose occupancy.
apo = collagen("er_apo_plod3_dimer")
one = collagen("er_plod3_single_fe")
iron = collagen("er_labile_fe2")
active = collagen("er_active_plod3")
early = collagen("er_early_alpha5_lys")
post = collagen("er_lh3_alpha5_hyl")
hyl = collagen("er_early_alpha5_hyl")
parts: tuple[Component, ...] = (
    Plod3Hydroxylation(enzyme=active, substrate=early, ready=nascent, hyl=hyl, post=post,
                       donor=keto, oxygen=oxygen, acid=succinate, gas=gas),
    LH3IronLoading(apo=apo, one=one, iron=iron, holo=active),
    Access(pool=iron).named("er_fe2_loading"),
    Access(pool=apo).named("plod3_apo_access"),
    synthesis(apo, 0.05 * U / T, source="Retain prior delivery rate before metal loading."),
    degradation(apo, 0.05 / T, source="Borrow free LH3 lifetime of 20 T."),
    degradation(active, 0.05 / T, source="Borrow P3H2 20 T ER lifetime."),
)
start: dict[Stock, Quantity] = {
    apo: 0 * U, one: 0 * U, iron: 2 * U, active: 1 * U, post: 0 * U, early: 0 * U, hyl: 0 * U,
}
