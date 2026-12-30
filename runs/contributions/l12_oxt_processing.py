"""P01178. The prohormone cut and amidation that make granule oxytocin.

What the record supports, and what it does not. The signed PCSK2 to OXT
edge rests on PMID 11690596 (Green et al., Biol Psychiatry
2001;50:609-613), a study of plasma oxytocin peptide forms in boys with
autistic disorder and age-matched controls. It names no enzyme, no
tissue and no cleavage site, and its clinical and behavioural findings
are outside this cell and are not carried over in any form. What it does
state as background, and what is useful here, is the chain: oxytocin is
made as a prohormone that is sequentially processed into the amidated
active form and into C-terminally extended forms, collectively OT-X,
which it measures as a distinct species. So the physiological step
behind a negative sign on the precursor is ordinary prohormone
processing, and the intermediate is the extended form.

The gap this fills. l05_oxt holds the granule, exocytosis and receptor
half of the oxytocin route and records in its own docstring that no
precursor cleavage is resolved, supplying the co-packaged
oxytocin-neurophysin I cohort directly. The enzymes are already here:
PC2 matured through 7B2 in l02_gcg, which l05_pcsk2_sst uses for
prosomatostatin and l02_gcg for proglucagon, and granule PAM/PAL in
l09_pam. This module runs pro-oxytocin/neurophysin through them: PC2
cuts it into one C-terminally extended oxytocin and one neurophysin I,
PAM finishes the amide and releases glyoxylate, and the amidated
hormone pairs with its neurophysin to give the loaded cohort l05_oxt
already consumes.

What changes for a downstream partner of OXT. Every pair formed enters
OxytocinExocytosis in l05_oxt, so calcium-dependent fusion, the external
oxytocin-neurophysin complex, OXTR occupancy in l08_oxtr and the LNPEP
processing that follows all respond to precursor supply instead of to a
hand-set granule amount; the OT-X pool stands beside the mature form, as
the record distinguishes them. Both enzymes are read, not consumed, so
PC2 and PAM keep working and stay available to their other clients, and
one glyoxylate joins the granule pool of l09_pam.

Values. From the record: the chain and the existence of the extended
intermediate, nothing quantitative that applies here. Borrowed: the 1/T
PC2 cut matches the maximal PC2 turnover l05_pcsk2_sst borrowed from
glicentin, and the 1/(U T) amidation and the pairing scales are l09_pam's
and l05_oxt's own. Assumed: that the enzymes act without being occupied,
a simplification against the explicit enzyme complex l05_pcsk2_sst
tracks, chosen so PC2 is not a second unpoliced consumer of the shared
enzyme pool; one extended oxytocin and one neurophysin I per precursor;
and that the carboxypeptidase trimming of the Gly-Lys-Arg extension and
the PHM hydroxylation step are lumped into these two reactions, with no
oxygen, ascorbate or copper charged, exactly as l09_pam does for
adrenomedullin. An effective precursor supply is off by default: no
Translation in this cell makes the oxytocin prohormone, and its amount
is unknown, not zero.

Implemented and parse-checked only; not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l09_turnover import shared_draws
from runs.contributions import l09_pam as pam
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l02_gcg import enzyme
from runs.contributions.l05_oxt import loaded
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class ProhormoneCut(Component):
    """PC2 cutting pro-oxytocin/neurophysin into an extended hormone.

    Borrow the 1/T maximal PC2 turnover l05_pcsk2_sst took from
    glicentin, applied here with the enzyme read rather than occupied,
    so PC2 stays available to prosomatostatin and proglucagon and gains
    no second unpoliced consumer. Acidic granule lumen and permissive
    calcium assumed, water buffered. One extended oxytocin and one
    neurophysin I per precursor; the Gly-Lys-Arg trimming by
    carboxypeptidase is lumped in.
    """
    protease: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    extended: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    cleavage = parameter(1 / (U * T), nonnegative=True)
    cut = cycle(rate=cleavage * protease * precursor,
                per_cycle=[move(1, precursor, extended), form(1, carrier)], publish_extent=True)


class HormoneAmidation(Component):
    """Granule PAM/PAL finishing the amide on the extended hormone.

    Keep the l09_pam 1/(U T) granule PAM/PAL activity and its
    convention of starting from the hydroxylated intermediate, so no
    oxygen or reductant is charged and one glyoxylate is left inside
    the granule. The extended form of PMID 11690596 stands for that
    intermediate. No release flow is included, unlike l09_pam's
    adrenomedullin case: the amide is handed to the l05_oxt granule
    cohort, which owns secretion through calcium-dependent fusion.
    """
    source = __doc__
    enzyme: Stock = reads_amount(U)
    intermediate: Stock = reads_amount(U)
    amide: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    finish = cycle(rate=activity * enzyme * intermediate,
                   per_cycle=[move(1, intermediate, amide), form(1, acid)], publish_extent=True)


class CarrierPackaging(SkaPairing):
    source = (
        "One neurophysin I binding equivalent per mature oxytocin, as "
        "l05_oxt counts it. Borrow its 1/(U T) association and 2 T "
        "residence scale for co-packaging inside the granule, which is "
        "tighter than the post-release recapture it models outside."
    )


precursor, extended, amidated, carrier = states = tuple(cell.stock(cytosol, name, U) for name in (
    "granule_pro_oxt_neurophysin1", "granule_oxt_extended",
    "granule_amidated_oxt", "granule_free_neurophysin1",
))
parts: tuple[Component, ...] = (
    ProhormoneCut(protease=enzyme, precursor=precursor, extended=extended,
                  carrier=carrier).named("l12_oxt_pc2_cut"),
    HormoneAmidation(enzyme=pam.active, intermediate=extended, amide=amidated,
                     acid=pam.glyoxylate).named("l12_oxt_amidation"),
    CarrierPackaging(first=amidated, second=carrier, pair=loaded).named("l12_oxt_packaging"),
    Access(pool=extended).named("l12_oxt_extended_access"),
    Access(pool=amidated).named("l12_oxt_amidated_access"),
    Access(pool=carrier).named("l12_neurophysin1_access"),
    # l12b_caprin2_oxt now translates the prohormone from the OXT message, so
    # the zero-rate placeholder that stood in for it is removed and precursor
    # production has one owner. A run that wants a starting cohort sets it in
    # start below. Everything downstream of the precursor stays here.
    degradation(precursor, 0.05 / T, source=(
        "Assume a 20 T precursor lifetime, the convention for the other "
        "unsupplied cohorts here. Processed forms are protected."
    )),
)
# PC2 and PAM are read, not spent, so neither gains a policy, and the
# loaded cohort keeps its owner in l05_oxt, where exocytosis spends it.
# Count one chain through precursor, extended, amidated and the loaded
# pair; each pair also holds one neurophysin I.
# Compare OXTR occupancy, external complex and the extended-to-amidated
# ratio across precursor supply at fixed PC2 and PAM.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}

parts = (*parts, *shared_draws(precursor))
