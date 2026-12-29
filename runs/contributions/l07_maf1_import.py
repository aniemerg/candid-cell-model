"""MAF1 shuttles into the nucleus when mTORC1 stops marking it.

R-HSA-8944457: MAF1 translocates to the nucleus. Reactome lists
LAMTOR1 to LAMTOR4, MLST8 and RHEB as regulators, which is the
Ragulator and mTORC1 machinery, with no stoichiometry.

Measured, human cancer cells. Shor 2010 (PMID 20233713, J Biol Chem)
found by quantitative phospho-proteomics a Ser-75 phosphopeptide from
MAF1; treating cells with the mTOR active-site inhibitor WYE-132 or
with the rapamycin analogue CCI-779 caused a rapid loss of that
phosphorylation, which was not seen with cytotoxic agents or unrelated
inhibitors; and that dephosphorylation correlated with MAF1
accumulating in the nucleus together with a marked decline in cellular
pre-tRNA. MAF1 depletion by siRNA raised basal pre-tRNA and made tRNA
synthesis refractory to mTOR inhibitors, and S75A and four-site mutants
progressively deepened basal tRNA repression. So the direction is
measured in both senses: the mark keeps MAF1 out of the nucleus, and
nuclear MAF1 lowers Pol III output.

What this resolves. l04_maf1 states that MAF1 localization and
phosphoregulation remain implicit and holds a fixed active nuclear
cohort of 0.25 U. This file resolves the localization half: the same
nuclear pool is now the far end of a shuttle, so how much MAF1 is
available to occlude Pol III follows from mTORC1 activity instead of
being set by hand. The repression itself, the binding to POLR3G and
POLR3GL, that pool's start and its sharing policy all stay with
l04_maf1, unchanged.

Model. Three states of one conserved cohort: cytosolic MAF1 marked on
Ser-75, cytosolic unmarked MAF1, and the nuclear pool of l04_maf1.
mTORC1 activity marks the unmarked cytosolic form; an effective
phosphatase step removes the mark; only the unmarked form is imported;
and nuclear MAF1 returns to the cytosolic unmarked pool, so the mark is
the only gate. Ser-60, Thr-64 and Ser-68, which the same paper reports
as conserved and contributing, are folded into the one mark: counting
them separately would need site-resolved rates that the paper does not
give, so one mark stands for the set, and the four-site mutant result
is not represented.

Conditioning, and what it absorbs. This cell has no active mTORC1
stock to read, so GTP-loaded RHEB of l09_rheb stands in as the proxy
for mTORC1 activity: it is one of the regulators the event itself
lists, it sits upstream of the kinase, and it is already driven by the
TSC1:TSC2:TBC1D7 GAP of l02_tsc1 and the Ragulator work in
l09_usp32_lamtor1 and l09_raptor. It is read with a 1 U midpoint and
is not consumed, the same convention l07_pparg_corepressor uses for its
agonist. The marking coefficient therefore absorbs mTOR kinase
abundance, its localization and ATP, none of which is counted here,
and the proxy overstates directness: RHEB-GTP is not mTOR activity,
and an inhibitor acts on the kinase rather than on RHEB. Lowering the
marking coefficient is the WYE-132 arm of the comparison; lowering
RHEB-GTP is the upstream arm, and the two are not equivalent.

Rates, all assumed. Marking at 1/(U T) against unit RHEB-GTP, an
effective 0.5/T loss of the mark, 0.5/T import of the unmarked form
and 0.25/T return from the nucleus, giving a resting distribution
weighted to the nucleus when the mark is absent and to the cytosol when
it is present. These are the nuclear-transport and contact scales this
cell uses elsewhere, for instance the FABP4 carrier of
l07_fabp4_pparg_gk; none is a MAF1 measurement, and no half-life in
hours is mapped to T. Turnover is left out, as l04_maf1 and l07_mediator
leave it out for their structural pools, so MAF1 is conserved across the
three states over the interval; the cytosolic unmarked pool starts at
0.25 U, matching the nuclear cohort, so the total is 0.5 U.

What sees the change. The source and destination that move in opposite
directions are the cytosolic pool and the nuclear pool. The delivered
cargo is used by l04_maf1: each nuclear MAF1 occludes one idle POLR3G
of l07_pol3 or one POLR3GL of l04_pol3gl, under the allocation policy
that file already carries, and an occluded polymerase cannot initiate.
So more nuclear MAF1 means less free Pol III for the type 2 tRNA genes
of l07_pol3, the type 1 5S genes transcribed in l05_rpl5 and the 7SL
route of l06_rn7sl, and therefore less pre-tRNA, less 5S rRNA for the
RPL5 and RPL11 particle, and less 7SL. That decline in pre-tRNA is the
measured readout of Shor 2010, now reached from mTORC1 through
localization rather than asserted.

Conditional on the growth state its proxy carries: with RHEB-GTP at
zero in the generic baseline, MAF1 goes to the nucleus and represses
Pol III, which is the mTOR-inhibited arm. Compare RHEB-GTP low and
high, and separately the marking coefficient at zero and at its
assumed value, and follow the three MAF1 states, occluded and free Pol
III of both forms, pre-tRNA, 5S rRNA and 7SL. Implemented and parsed
only, not run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, move, parameter, reads_amount
from runs.contributions import l04_maf1 as repressor
from runs.contributions.l09_rheb import loaded as rheb_gtp
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Maf1Shuttle(Component):
    source = (
        "PMID 20233713. One Ser-75 mark per MAF1, standing for the four "
        "conserved sites together. Assume 1/(U T) marking at unit "
        "mTORC1 proxy, an effective 0.5/T loss of the mark, 0.5/T import "
        "of the unmarked form and 0.25/T return. The marking rate "
        "absorbs mTOR abundance, localization and ATP. The mTORC1 proxy "
        "is read with a 1 U midpoint and is not consumed. No MAF1 "
        "transport or phosphorylation rate was found."
    )
    plain: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    nuclear: Stock = reads_amount(U)
    signal: Stock = reads_amount(U)
    marking = parameter(1 / (U * T), nonnegative=True)
    demarking = parameter(0.5 / T, nonnegative=True)
    entry = parameter(0.5 / T, nonnegative=True)
    back = parameter(0.25 / T, nonnegative=True)
    midpoint = parameter(1 * U)
    mark = cycle(rate=marking * plain * signal / (midpoint + signal),
                 per_cycle=[move(1, plain, marked)], publish_extent=True)
    unmark = cycle(rate=demarking * marked, per_cycle=[move(1, marked, plain)])
    enter_nucleus = flow(source=plain, target=nuclear, rate=entry * plain, publish_total=True)
    leave_nucleus = flow(source=nuclear, target=plain, rate=back * nuclear)


plain = cell.stock(cytosol, "cytosolic_maf1", U)
marked = cell.stock(cytosol, "cytosolic_maf1_ps75", U)
# The unmarked cytosolic pool is drawn by marking and by import, so its
# one policy sits here with its owner. The marked pool is drawn only by
# demarking. The nuclear pool keeps its declaration, start and the
# allocation policy that l04_maf1 gives it, and RHEB-GTP keeps its
# policy in l09_rheb and is only read here.
parts: tuple[Component, ...] = (
    Maf1Shuttle(plain=plain, marked=marked, nuclear=repressor.free,
                signal=rheb_gtp).named("l07_maf1_nuclear_shuttle"),
    Access(pool=plain).named("l07_cytosolic_maf1_access"),
)
# One conserved cohort. The cytosolic unmarked pool matches the 0.25 U
# nuclear cohort of l04_maf1, for 0.5 U of MAF1 in all, and nothing
# starts marked. No turnover over this interval.
start: dict[Stock, Quantity] = {plain: 0.25 * U, marked: 0 * U}
