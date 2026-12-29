"""ZNF521 with SMRT-HDAC3 holds RUNX2 away from its bone genes.

Reactome R-HSA-9008137 (release 99, nucleoplasm): RUNX2 binds ZNF521
and HDAC3. Hesse et al. 2010 (J Cell Biol 191:1271, PMID 21173110):
Zfp521 controls bone mass by HDAC3-dependent attenuation of Runx2
activity. The abstract gives the dependence on HDAC3 and the
direction, not an affinity, a stoichiometry or a rate.

The inhibitor this cell was missing. l04_bglap_yap1 built the YAP1
arm of the BGLAP event and recorded that the ZNF521 arm could not be
built because ZNF521 had no stock and its HDAC3 route was
unrepresented. Both halves are available now: ZNF521 is declared
here and the active SMRT:HDAC3 complex already exists.

New stock. Free nuclear ZNF521, with one supply and one loss, here
and nowhere else. Supply is zero by default, a skeletal-context
cohort, as for the other context-specific factors.

Reused stocks. Nuclear RUNX2 is the pool of l09_runx2_skp2, drawn by
SP7 pairing, the HEY1 hold, the SMAD6 OSE2 element, the BGLAP and
COL1A1 promoters, the HDAC6 pair and SCF-SKP2 tagging, with its one
policy there. The deacetylase is the S424-phosphorylated SMRT:HDAC3
complex of l07_pp4, whose one policy is in l10_nr3c1 and which the
RARB2 element, the SLC2A4 sites and the SUMO-NR3C1 repression also
draw on.

Model. ZNF521, RUNX2 and one active SMRT:HDAC3 complex assemble in
one concerted reversible step, and all three return on release. The
complex has no promoter contact: the attenuation is represented as
RUNX2 held away from its genes, which is what the paper measures as
lower Runx2 activity.

Which partner limits, and what sees it. All three are conditional.
ZNF521 limits while its supply is small, RUNX2 once ZNF521 exceeds
it, and the deacetylase complex whenever that closed cohort is
spent elsewhere, which is the HDAC3 dependence: with no SMRT:HDAC3
nothing is held, however much ZNF521 there is. What sees it: every
RUNX2 held is one withheld from SP7 pairing and its UCMA output,
from the SMAD6 OSE2 element, from the BGLAP promoter and its RB1
and YAP1 states, from COL1A1 and so from procollagen I, and out of
reach of SKP2 until release. On the other side, each complex held is
one SMRT:HDAC3 withheld from the RARB2, SLC2A4 and NR3C1 repression
sites. Count each held unit once in all three totals.

Assumed. One of each per complex and the 1/(U² T) concerted
association with 2 T residence used for other concerted nuclear
assemblies; the interaction and its HDAC3 dependence are measured,
the rates are not. No deacetylase reaction is given to the held
complex: its substrate at RUNX2 target genes is not resolved here,
unknown rather than zero, so the attenuation acts by sequestration
alone, an upper bound in that it also protects RUNX2 from SKP2. A 10
T lifetime for free ZNF521 follows other free nuclear factors, and
held ZNF521 is exempt. Implemented without a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_pp4 import hdac3_p
from runs.contributions.l09_runx2_skp2 import nuclear as runx2
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class RunxAttenuation(Component):
    source = (
        "R-HSA-9008137; PMID 21173110: Zfp521 attenuates Runx2 activity "
        "in an HDAC3-dependent way. One of each per complex. Assume a "
        "concerted 1/(U² T) association and 2 T residence, as for other "
        "concerted nuclear assemblies. The order of binding is not "
        "resolved and is absorbed here. No rate is measured."
    )
    factor: Stock = reads_amount(U)
    runx: Stock = reads_amount(U)
    deacetylase: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    association = parameter(1 / (U * U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    hold = cycle(rate=association * factor * runx * deacetylase,
                 per_cycle=[spend(1, factor), spend(1, runx), spend(1, deacetylase),
                            form(1, held)], publish_extent=True)
    free_again = cycle(rate=release * held,
                       per_cycle=[spend(1, held), form(1, factor), form(1, runx),
                                  form(1, deacetylase)])


znf521, held = states = tuple(cell.stock(nucleus, key, U) for key in (
    "free_znf521", "znf521_runx2_smrt_hdac3",
))
# Nuclear RUNX2 and the SMRT:HDAC3 complex each keep their one policy,
# in l09_runx2_skp2 and l10_nr3c1. Assembly and loss draw free ZNF521,
# owned here. The held complex is drawn only by its own release.
parts: tuple[Component, ...] = (
    synthesis(znf521, 0 * U / T, source="Optional skeletal ZNF521 input, zero by default."),
    degradation(znf521, 0.1 / T, source=(
        "Assume a 10 T lifetime for free ZNF521, as for other free "
        "nuclear factors. Held ZNF521 is exempt.")),
    RunxAttenuation(factor=znf521, runx=runx2, deacetylase=hdac3_p,
                    held=held).named("l04_znf521_runx2_hdac3_hold"),
    RemodelerAccess(pool=znf521).named("l04_free_znf521_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
