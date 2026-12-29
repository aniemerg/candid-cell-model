"""Q6PHR2 on P10071. ULK3 marks SUFU-held GLI3 off the PKA route.

PMID 19878745 (Maloverjan et al., Exp Cell Res 2010;316:627-637)
identifies ULK3 as a serine/threonine kinase that phosphorylates GLI
proteins and acts as a positive regulator of the Hedgehog pathway: its
kinase activity is required for the effect on GLI-dependent
transcription. The record does not give the residues, the number of
sites, a rate, or the step by which phosphorylation raises GLI output,
and a signed edge alone fixes none of those.

The step implemented, and the one left out. This cell already holds the
GLI3 fork: l12_gli3_ift keeps full-length GLI3 held by SUFU at the
ciliary base, l09_gli3_pka primes that same pool on six C-terminal
sites with PKA and six ATP, and the primed form leaves the activator
route toward the truncated repressor through CK1, GSK3 and the
proteasome. ULK3 is here too, as the active kinase cohort of l09_ulk3
that phosphorylates IST1 at the midbody. What this module adds is the
GLI3 arm of that kinase: ULK3 marks the SUFU-held full-length GLI3 on a
site set distinct from the PKA six, and a marked chain is not a
substrate for PKA priming until the mark comes off. The positive effect
is therefore represented as competition for the substrate, which
withholds GLI3 from repressor production, and not as a direct increase
in activator output: the record supports the kinase and the direction
but not an activating conformational step, so none is asserted. Whether
ULK3 also acts on the ciliary tip pool, on cytosolic full-length GLI3,
or on GLI1 and GLI2, which the same study reports as substrates, is
unknown here and not zero.

What changes for a downstream partner of GLI3. Less SUFU-held GLI3
reaches the p6 form of l09_gli3_pka, so less of it continues to the
truncated repressor, and the ciliary boarding route of l12_gli3_ift and
the SPOP and DZIP1 routes that share this pool see a smaller free
substrate while chains are marked. Each mark spends one ATP from the
shared cytosolic pool and the reset returns one free phosphate.

Values. From the record: that ULK3 phosphorylates GLI proteins, that its
kinase activity is required, and the positive direction on
GLI-dependent transcription. Not in it: residues, site count, rate, or
the activating mechanism. Borrowed: 0.25/(U^2 T) is the transfer
constant l09_ulk3 uses for IST1 at unit kinase and ATP, kept so the two
substrates of the same kinase stay comparable. Assumed: one mark per
chain, because the site count is unknown and a single pooled mark avoids
inventing a stoichiometry, which also means the ATP debit here is one
rather than the six Reactome counts for the PKA route; an effective
0.5/T reset standing for an unidentified phosphatase, which is what
keeps the marked pool finite and returns the chain; and that a marked
chain is unavailable to PKA, the simplification that carries the
competition. The kinase is read, not consumed, so it is retained and
keeps working on IST1 as well.

Implemented and parse-checked only; not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l09_turnover import Access
from runs.contributions.l09_ulk3 import active as ulk3
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l12_gli3_ift import basal
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class GliMarking(Component):
    """ULK3 marking SUFU-held GLI3, and the effective reset."""
    source = (
        "PMID 19878745, direction only: ULK3 phosphorylates GLI "
        "proteins and positively regulates Hedgehog output, with its "
        "kinase activity required. Borrow the 0.25/(U^2 T) transfer "
        "l09_ulk3 uses for IST1 at unit kinase and ATP, and assume one "
        "pooled mark per chain, since the sites are unknown, and a "
        "0.5/T effective reset for an unidentified phosphatase. The "
        "kinase is read, not consumed."
    )
    kinase: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    activity = parameter(0.25 / (U * U * T), nonnegative=True)
    reversal = parameter(0.5 / T, nonnegative=True)
    mark = cycle(rate=activity * kinase * substrate * atp,
                 per_cycle=[move(1, substrate, marked), move(1, atp, adp)], publish_extent=True)
    reset = cycle(rate=reversal * marked,
                  per_cycle=[move(1, marked, substrate), form(1, pi)], publish_extent=True)


marked = cell.stock(cytosol, "ulk3_marked_sufu_gli3", U)
parts: tuple[Component, ...] = (
    GliMarking(kinase=ulk3, substrate=basal, marked=marked, atp=atp_c, adp=adp_c,
               pi=phosphate_c).named("l12_ulk3_gli3_marking"),
    Access(pool=marked).named("l12_ulk3_gli3_access"),
)
# sufu_gli3 keeps its one policy, sufu_gli3_access in l12_gli3_ift, and
# the nucleotide pools keep theirs. The marked chain counts toward GLI3
# and SUFU totals and carries one phosphate until the reset.
# Compare p6-GLI3, truncated repressor and ciliary GLI3 boarding across
# active ULK3 at fixed PKA, then across PKA at fixed ULK3.
start: dict[Stock, Quantity] = {marked: 0 * U}
