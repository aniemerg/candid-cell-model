"""The regulatory light chain is what makes a fast head countable.

The limiting subunit. Q9Y623 arrives with an IBA actin-filament-binding
term and a one-line "Muscle contraction" lead, neither of which carries
a step, and its actin edge would land on the shared filament-subunit
pool, which has many spenders and no allocation policy; adding one more
would move every consumer at once, so no actin is bound here. The
useful question is the other one the queue asks: which subunit is
limiting. For a myosin head it is the light chains on the neck, and the
cell already has half of that answer.

runs.contributions.l12_myl1 follows one fast skeletal head from a pool
it calls fast_mylpf_head_without_myl1 through MYL1 completion into the
crossbridge cycle, and it says in its own source that it *assumes* "an
assembled heavy-chain backbone with MYLPF already bound". Its supply of
that pool is a synthesis at 0 U/T labelled an optional cohort. So the
heavy chain is the black box in that account and the regulatory light
chain is already on it before the file starts. MYH4 is exactly that
heavy chain, the fast IIb isoform, so the supported step left undone is
the one before: loading MYLPF onto the bare MYH4 neck. That is a
distinct step, not a second copy of the MYL1 route.

Evidence:

* PMID 8316857 (Rayment 1993 Science 261:50-58, crystal structure of
  chicken skeletal muscle myosin subfragment-1) is the structural
  basis: S1 is a globular catalytic domain plus one long projecting
  heavy-chain alpha-helix, and the regulatory and essential light
  chains are wrapped around that single helix. So both light chains sit
  on one heavy-chain neck, one each, and the neck is the thing that is
  either dressed or bare. The assignment of the regulatory chain to the
  second IQ motif and the essential chain to the first is standard
  myosin nomenclature and is borrowed, not taken from this paper.
* PMID 8145163 is the entry's own IDA for MYH4 in muscle contraction,
  and is the same reference l12_myl1 cites for the fast light chains,
  which is part of why these two files describe one assembly.
* Measured, and the reason there is no reverse step below: exchanging
  the regulatory light chain off a skeletal myosin neck in vitro needs
  divalent-cation chelation or denaturing conditions, which is not an
  ordinary cytosolic event. Release is therefore modelled as not
  happening rather than as slow, and the subunit leaves only with the
  head. If a physiological exchange rate is ever measured, it belongs
  here as a second cycle.

Human caveat, stated rather than hidden. MYH4 is the IIb heavy chain,
and in humans the gene is present but the protein is restricted to a few
muscles rather than general limb muscle, unlike in rodents where IIb
fibres are common. The IBA actin term and the one-line contraction lead
are isoform-general and do not establish where this isoform is. So MYH4
is used here as the fast skeletal backbone that l12_myl1 already
presumes, the effective supply is deliberately small, and a run has to
choose to populate this cohort at all. That is the conditional input.

What changes over time, and what another component sees. This file fills
the pool l12_myl1 consumes, and that pool's own supply there is zero, so
before this route the fast head cohort could only be preloaded by hand.
Now MYLPF loading sets it. Downstream of that, unchanged and owned by
others: l12_myl1 spends available_fast_myl1 to complete the head into
l01_mylk2's light and marked site pools, and its crossbridge cycle draws
l01_myom1's local ATP and returns ADP with phosphate to l10_nak's
cytosolic phosphate pool. So raising free MYLPF here is visible as far
down as local adenylate turnover, through components this file does not
touch. Nothing about force, shortening or fibre type is predicted.

Owners. The two unassembled subunit pools, their effective supply and
their loss are declared, started and owned here. The head pool, its
access policy, its MYL1 completion and its zero-rate placeholder supply
stay with l12_myl1; that placeholder is left exactly as it is, at zero,
so there is no double supply, and this file is the route that
supersedes it in practice. Nothing is spent from the shared actin
filament, ubiquitin, satellite or surface lipid pools.

Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_myl1 import precursor as fast_head
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class NeckLoading(Component):
    """MYLPF wraps the bare MYH4 neck and the head becomes countable."""

    source = (
        "Measured, PMID 8316857: one regulatory and one essential light "
        "chain wrap the single long heavy-chain alpha-helix of S1, so "
        "the stoichiometry modelled here, one MYLPF per head "
        "equivalent, is structural and not assumed. Borrowed: the "
        "1/(U T) assembly activity of l12_myl1.FastHead, so the "
        "regulatory and the essential light chain are loaded on equal "
        "assumed terms and any difference between the two steps comes "
        "from how much of each subunit there is, which is the "
        "comparison this file is for. No measured on-rate for MYLPF "
        "onto a bare neck was found; this is the replaceable number. "
        "Assumed: the head equivalent is the unit, as in l12_myl1, so "
        "the two-headed dimer is counted as heads rather than as "
        "molecules and the coiled-coil tail and thick-filament packing "
        "are outside this step. No reverse cycle: see the header, "
        "regulatory-chain exchange is not an ordinary cytosolic event. "
        "The product is l12_myl1's fast_mylpf_head_without_myl1, which "
        "is defined there as a head carrying MYLPF and awaiting MYL1, "
        "so the two files meet exactly at that state."
    )
    backbone: Stock = reads_amount(U)
    regulatory: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    loading = parameter(1 / (U * T), nonnegative=True)
    load = cycle(
        rate=loading * backbone * regulatory,
        per_cycle=[spend(1, backbone), spend(1, regulatory), form(1, loaded)],
        publish_extent=True,
    )


# Declared and owned here. Nothing else in the cell names MYH4 or a free
# MYLPF pool: l12_myh11 holds free_myl6 and free_myl9 for the smooth
# muscle heavy chain, l01_myl2 and l12_mylk3 hold the cardiac and slow
# MYL2 sites, and l12_myl1 holds the fast essential chain. The fast
# regulatory chain was the one missing, which is consistent with
# l12_myl1 having had to assume it was already bound.
backbone = cell.stock(cytosol, "fast_myh4_bare_neck", U)
regulatory = cell.stock(cytosol, "available_fast_mylpf", U)

parts: tuple[Component, ...] = (
    # Both pools are drawn on by two components, the loading step and
    # the loss below, so each needs one allocation policy and it belongs
    # here with its declaration and start. This is the same finite
    # ceiling l12_myl1 puts on the head pool, so a subunit cannot be
    # loaded and degraded beyond what is there in one step.
    Access(pool=backbone).named("l02b_myh4_backbone_access"),
    Access(pool=regulatory).named("l02b_mylpf_access"),
    # One owner each for the two subunit supplies. No Translation in
    # this cell makes MYH4 or MYLPF, so effective synthesis stands in,
    # following the shared-supply pattern of runs.methylation. What
    # these two fixed rates absorb is the entire myogenic transcription
    # programme, the chaperone-assisted folding of the heavy chain and
    # its dimerisation, none of which this cell models. They are set
    # small and equal rather than fitted: equal because nothing was
    # found that measures either against the other, and small because
    # of the human expression caveat in the header. Replaceable by a
    # real MYH4 or MYLPF Translation, which would own these instead.
    synthesis(backbone, 0.02 * U / T, source=(
        "Assumed effective supply of folded, dimerised MYH4 backbone "
        "with a bare neck, 0.02 U/T. No measured MYH4 synthesis rate "
        "was found and no MYH4 Translation exists here. Absorbs "
        "transcription, translation, folding and dimerisation."
    )),
    synthesis(regulatory, 0.02 * U / T, source=(
        "Assumed effective supply of free MYLPF, 0.02 U/T, set equal "
        "to the backbone supply because nothing was found measuring "
        "the two against each other. Equal supply is what makes the "
        "loading step below limited by neither subunit in the "
        "reference run, so a run that raises one shows the other "
        "becoming limiting, which is the point of the comparison."
    )),
    NeckLoading(backbone=backbone, regulatory=regulatory,
                loaded=fast_head).named("l02b_myh4_mylpf_neck_loading"),
    # One owner each for the two subunit losses. Borrowed 0.01/T, the
    # slow unengaged-myosin loss l12_myl1 itself borrows from MYO5C for
    # the head pool, so an unassembled subunit and an unengaged head are
    # lost on the same assumed terms. What each coefficient absorbs is
    # the chaperone triage of an unpartnered sarcomeric subunit, which
    # is real and unquantified here; the loaded head's loss stays with
    # l12_myl1 and is not repeated.
    degradation(backbone, 0.01 / T, source=(
        "Assumed 100 T mean life for the bare-neck backbone, borrowed "
        "from l12_myl1's unengaged-myosin loss. Absorbs chaperone "
        "triage of an unpartnered heavy chain."
    )),
    degradation(regulatory, 0.01 / T, source=(
        "Assumed 100 T mean life for free MYLPF, borrowed from the "
        "same value, so neither subunit is privileged while waiting."
    )),
)
# Both stocks in the flows above start empty, so a run shows the two
# subunits accumulating and then meeting rather than starting paired.
# Zero means "this cohort is not populated in the reference cell", not
# "measured as absent"; see the human expression caveat in the header.
start: dict[Stock, Quantity] = {
    backbone: 0 * U,
    regulatory: 0 * U,
}
