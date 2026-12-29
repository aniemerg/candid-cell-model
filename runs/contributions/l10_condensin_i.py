"""R-HSA-2514854. CDK1 switches condensin I on, and only then does it work.

This cell has condensin II: l07_condensin_ii docks it on the H4K20me1 mark
and l06b_ncapd3_cdk1 marks NCAPD3 and licenses PLK1 on the docked complex.
Condensin I, the SMC2:SMC4:NCAPD2:NCAPG:NCAPH holoenzyme, was absent. The
two complexes are not interchangeable: condensin II is nuclear through
prophase, condensin I reaches chromosomes only after the nuclear envelope
breaks down, and the event's own first reference is the in vitro
demonstration that Cdc2 phosphorylation activates it.

Enzyme and form: the kinase is the mitotic cyclin B1-CDK1 pair, and the
form that changes is condensin I itself, unphosphorylated to
phosphorylated. The downstream process that distinguishes the
phosphorylated form is the one Kimura et al. measured: only it has
supercoiling activity, so only it compacts chromatin. Here that is written
as the activated holoenzyme moving open chromatin to closed at one ATP per
unit, beside the H2AK119ub-associated compaction already in
runs.accessibility, which makes condensin I a third claimant on the open
chromatin that every promoter-binding module in this cell reads through
the recruitable gate. The mark is reversible, so the complex cycles and
the phosphate goes to the shared pool.

Implemented and parse-checked only. Not run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs import accessibility as ac
from runs.contributions.l04_rnmt_t77 import pair as nuclear_cdk1
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.nuclear_inventory import cell, nucleus


class CondensinOneActivation(Component):
    source = (
        "Measured: Reactome R-HSA-2514854, 'CDK1 phosphorylates condensin "
        "I', with CCNB1 (P14635) and CCNB2 (O95067) as the catalyst group "
        "and NCAPD2 (Q15021), NCAPG (Q9BPX3), NCAPH (Q15003) and SMC4 "
        "(Q9NTJ3) among the subunits of the input and output complex. "
        "Kimura et al. 1998 Science 282:487 (PMID 9774278), "
        "'Phosphorylation and activation of 13S condensin by Cdc2 in "
        "vitro', is the measurement that the phosphorylated form is the "
        "active one, and Kimura et al. 2001 J Biol Chem 276:5417 (PMID "
        "11136719) show a human condensin complex condensing chromosomes "
        "in Xenopus egg extracts. "
        "Borrowed: the nuclear mitotic CCNB1-CDK1 pool of l04_rnmt_t77, "
        "which l06b_ncapd3_cdk1 uses for the condensin II mark; the "
        "1/(U^2 T) transfer scale and one ATP per mark from that module "
        "and from l10_cdca5_cdk1; the 1/T lumped removal it takes from "
        "l01_sgo1, no phosphatase being identified for this mark either; "
        "the shared cytosolic ATP, ADP and phosphate; and the open and "
        "closed chromatin pools of runs.accessibility with the "
        "0.5/(U T) scale its own compaction uses. "
        "Assumed: one effective mark for the whole complex. CDK1 "
        "phosphorylates several subunits and Kimura et al. do not resolve "
        "which carries the activation, so one phosphate stands for the set "
        "and the subunits are not separated; an explicit per-subunit "
        "account would replace this. Also assumed: that the unphosphorylated "
        "complex has no supercoiling activity at all, the strong reading of "
        "'activation', which is the first thing to relax if a basal rate is "
        "measured; and that nuclear envelope breakdown has already brought "
        "the complex to chromatin, which this cell does not model, so the "
        "contact is given rather than derived and the complex is declared in "
        "the nucleus as condensin II is, not in the interphase cytoplasm "
        "where condensin I actually sits. "
        "Hepatocyte copy numbers for NCAPD2, NCAPG and SMC4 (1.63e4, 5.26e3 "
        "and 4.63e3 per cell, Niu et al., PMID 35579278) are total protein "
        "and cannot say how much assembled holoenzyme that is, so none is "
        "scaled to U; the starting amount is matched to condensin II's "
        "instead, for comparison. The kinase is retained."
    )
    kinase: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    opened: Stock = reads_amount(U)
    closed: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    removal = parameter(1 / T, nonnegative=True)
    supercoiling = parameter(0.5 / (U * T), nonnegative=True)
    mark = cycle(
        rate=transfer * kinase * free * atp,
        per_cycle=[move(1, free, marked), move(1, atp, adp)], publish_extent=True,
    )
    unmark = cycle(
        rate=removal * marked,
        per_cycle=[move(1, marked, free), form(1, pi)], publish_extent=True,
    )
    compact = cycle(
        rate=supercoiling * marked * opened,
        per_cycle=[move(1, opened, closed), move(1, atp, adp)], publish_extent=True,
    )


# Two states of one complex, with no supply and no loss: l07_condensin_ii
# leaves condensin II's assembly and subunit turnover unresolved for the same
# short mitotic interval, and the same is done here rather than inventing a
# birth and a death for a five-subunit holoenzyme. The free form is drawn only
# by the mark and the marked form only by its removal, so neither needs an
# allocation policy; the open chromatin they now contest gains its one policy
# in its owner, runs.accessibility, and cytosolic ATP keeps its own in
# l10_exchange. Closed chromatin, ADP and phosphate are only formed.
free = cell.stock(nucleus, "condensin_i", U)
marked = cell.stock(nucleus, "condensin_i_cdk1", U)
parts: tuple[Component, ...] = (
    CondensinOneActivation(kinase=nuclear_cdk1, free=free, marked=marked, opened=ac.opened,
                           closed=ac.closed, atp=atp_c, adp=adp_c,
                           pi=phosphate_c).named("l10_condensin_i_activation"),
)
start: dict[Stock, Quantity] = {free: 0.5 * U, marked: 0 * U}
