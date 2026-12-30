"""Q5SZQ8 CELF3 and P45379 TNNT2. The state that matters is CELF3 held
on the cardiac troponin T pre-mRNA at its muscle-specific splicing
enhancer. CELF3 is the regulator, the TNNT2 pre-mRNA is the substrate
that responds, and the response is inclusion of exon 5 instead of
skipping. Vary nuclear CELF3 at fixed precursor and compare the two
message populations, ribosome allocation, and the TNNT2 protein that
reaches tropomyosin anchoring (l01_tnnt2_tpm) and troponin assembly
(l01_tnni3).

PMID 11158314 (Ladd 2001, Mol Cell Biol 21:1285; in vitro binding and
minigene transfection): CELF proteins, the family that includes CELF3,
bound MSE-containing cTNT RNAs and activated MSE-dependent inclusion
of exon 5 in cTNT minigenes in vivo, and exon inclusion predominates
in embryonic and not adult striated muscle. Two family members are
highly restricted to brain, so a cardiac role for CELF3 itself is not
established and this cohort is a minigene-supported hypothesis, not a
claim about the adult heart. The entry's other record, PMID 15009664,
concerns tau exon 10 and a different substrate; it is not used here.

Demonstrated: MSE binding and activation of exon 5 inclusion.
Assumed: every rate, one CELF3 per precursor, and that skipping is
the route taken when no CELF3 is bound. The MSE count, the chicken
and human sequence differences and the U2AF and PTB contributions are
not resolved and are absorbed into the basal skipping rate.

Limited case: the cell keeps one TNNT2 protein pool, so both messages
translate into it and the exon 5 difference is carried in the message
populations only. No functional difference between the two protein
isoforms is asserted. This file owns the supply of that pool, which
had none before, and adds no loss term for it, as for the other
troponin chains of l01_tnni3. Count one RNA through the bound state,
either resolved state, TAP carriage and the message.
Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l09_turnover import shared_draws
from runs.contributions import l04_adar2 as export, translation as tr
from runs.contributions.l01_tnni3 import t as protein
from runs.contributions.l04_luc7l3 import LucChoice
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class EnhancerInclusion(LucChoice):
    source = (
        "PMID 11158314 gives direction only, no rate. Reuse the "
        "l04_luc7l3 exon choice unchanged: 1/(U T) capture of one "
        "precursor by one CELF3 and 1/T resolution, which returns "
        "the factor, so CELF3 acts catalytically on the pre-mRNA."
    )


class BasalSkipping(Component):
    source = (
        "PMID 11158314: without MSE activity the exon is skipped. "
        "Assumed 0.5/T, half the CELF3-dependent resolution at 1 U "
        "CELF3, so inclusion predominates at unit CELF3 and "
        "skipping takes over as CELF3 falls. The rate absorbs the "
        "unresolved basal spliceosome and repressor contributions."
    )
    precursor: Stock = reads_amount(U)
    skipped: Stock = reads_amount(U)
    rate = parameter(0.5 / T, nonnegative=True)
    skip = flow(source=precursor, target=skipped, rate=rate * precursor, publish_total=True)


# Owned here: nuclear CELF3, the TNNT2 precursor, its CELF3-bound and
# two resolved states, their TAP-carried forms and their messages. The
# precursor has two consumers, so it carries the one policy. Free
# ribosomes, the TAP pair and the TNNT2 protein pool keep their owners.
celf3, precursor, held, included, skipped = nuclear = tuple(
    cell.stock(nucleus, name, U) for name in (
        "free_celf3", "tnnt2_pre", "tnnt2_celf3", "tnnt2_exon5_included", "tnnt2_exon5_skipped",
    )
)
carried = {
    label: (cell.stock(nucleus, "tap_tnnt2_" + label, U),
            cell.stock(cytosol, "tnnt2_message_" + label, U),
            cell.stock(cytosol, "tnnt2_ribosomes_" + label, U))
    for label in ("included", "skipped")
}
parts: tuple[Component, ...] = (
    Access(pool=precursor).named("l01_tnnt2_splice_access"),
    EnhancerInclusion(factor=celf3, precursor=precursor, held=held,
                      product=included).named("l01_celf3_tnnt2_inclusion"),
    BasalSkipping(precursor=precursor, skipped=skipped).named("l01_tnnt2_basal_skipping"),
    *(component for label, resolved in (("included", included), ("skipped", skipped))
      for component in (
          export.HostDelivery(nuclear=resolved, receptor=export.tap.pair, loaded=carried[label][0],
                              message=carried[label][1]).named("l01_tnnt2_export_" + label),
          tr.Translation(message=carried[label][1], free=tr.free, engaged=carried[label][2],
                         product=protein).named("l01_tnnt2_translate_" + label),
      )),
    synthesis(celf3, 0 * U / T, source=(
        "Optional nuclear CELF3 pulse, off by default. No Translation makes "
        "CELF3 yet. The amount is unknown and not zero."
    )),
    degradation(celf3, 0.05 / T, source=(
        "Assume a 20 T free lifetime, as for the other optional nuclear "
        "factors. The only loss of CELF3. Bound CELF3 is protected."
    )),
)
start: dict[Stock, Quantity] = {
    s: 0 * U for s in (*nuclear, *(stock for group in carried.values() for stock in group))
}

parts = (*parts, *shared_draws(celf3))
