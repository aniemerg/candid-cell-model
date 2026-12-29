"""AGK's other job, and the one it has to give up to do it.

R-HSA-5696074, "AGK:Mg2+ phosphorylates MAG, DAG", in Glycerophospholipid
biosynthesis. The enzyme is in this cell and its own module says this
reaction is missing, in those words: l03_agk makes AGK a counted subunit of
the TIM22 carrier translocase and notes "AGK lipid kinase turnover
(R-HSA-5696074) is not modeled here". So the cell has an acylglycerol
kinase that only holds a protein-import complex together.

The question in two parts. Enzyme and form: AGK with Mg2+, a soluble
intermembrane-space lipid kinase acting on monoacylglycerol and
diacylglycerol at the outer membrane, and the form that matters is the free
one. That is the part worth having: l03_agk spends free AGK to build the
TIM22 complement, where the cited human work found the kinase activity
dispensable for that structural role, and this reaction reads the same free
pool without consuming it. One protein, two jobs, and they are not
independent, because assembling grooves withdraws AGK from the pool this
reaction reads. l03_agk set that up when it wrote "AGK supply can limit new
grooves"; the converse is now also true, and carrier import and lipid
phosphorylation move against each other.

Downstream, both products are already in use and that is what distinguishes
them from their substrates. The monoacylglycerol product joins the outer
mitochondrial 1-arachidonoyl LPA that l10_gpat2 makes from glycerol
3-phosphate and acylates onward to diarachidonoyl phosphatidate; the
diacylglycerol product joins the outer mitochondrial phosphatidate pool
l12_rmdn3 transfers, which is the same pool the cardiolipin route of
l03_crls1 depends on downstream. So phosphorylating a glyceride here is not
a side reaction: it feeds the mitochondrial phospholipid supply from a
second direction, without the acyl-CoA that the GPAT route spends.

Evidence
- The event's references include PMID 15939762 and PMID 22284826 on human
  acylglycerol kinase and its monoacylglycerol and diacylglycerol kinase
  activity, which is the reaction coded here, and PMID 25002142 among the
  work on the enzyme's roles. No rate is taken from them.
- l03_agk owns the free AGK pool and cites PMIDs 28712726 and 28712724 for
  human cells lacking AGK having less TIM22 complex and slower carrier
  import "with the lipid kinase activity dispensable for that role". That
  is the measured basis for treating the two jobs as separable and for
  reading, not consuming, the enzyme here.
- l10_gpat2 owns the outer mitochondrial 1-arachidonoyl LPA pool and
  l12_rmdn3 the outer mitochondrial phosphatidate pool. Both are produced
  into here and neither is redeclared.

Measured, borrowed, assumed
- Measured: that AGK phosphorylates monoacylglycerol and diacylglycerol,
  and that its structural role in TIM22 does not need that activity.
- Borrowed: the 1/(U² T) dilute transfer scale this cell uses for a kinase
  acting on a substrate and ATP together, as in l05_cdc25a and
  l10_cdca5_cdk1, and the shared cytosolic ATP and ADP pools. The
  intermembrane space is continuous with the cytosol through the outer
  membrane porins, so those pools are the right ones for an IMS-facing
  kinase and no separate compartment is introduced.
- Assumed: equal rates on the mono- and the diacylglycerol. The enzyme
  takes both and the cited work reports activity on each, but no
  comparative constant is carried here, so equality is the neutral choice
  and a measured pair should replace it. Mg2+ is buffered, as every
  divalent cofactor in these modules is, and one ATP becomes one ADP per
  phosphate with the phosphate staying on the lipid.
- Substrate species: the monoacylglycerol is declared as the
  1-arachidonoyl species so that its product is the pool l10_gpat2 already
  declares, rather than opening a second LPA pool for the same compartment;
  the diacylglycerol is left unspeciated, as the phosphatidate pool it
  feeds is. Both start empty and have no modelled source. The cell has
  diacylglycerol at the droplet, the Golgi and outside, in l05_pnpla2,
  l12_osbp and l11_cel, but none at the outer mitochondrial membrane and
  no transfer to it; lipase action and transfer into this compartment are
  separate events, so the two substrate pools are conditional pulses, in
  the way free DHA is in l11_alox12, and they are declared, started at zero
  and given their policies here, their owner.
- Not inferred: any effect of this reaction on TIM22 assembly beyond
  sharing the enzyme, and no sn-position chemistry. l03_agk's own
  unresolved questions about the second TIM9:TIM10 ring are untouched.

Material
One glyceride backbone and one phosphate per event: the lipid moves from
its pool to the phosphorylated pool and one ATP becomes one ADP, so the
cost appears in the shared nucleotide pools that everything else in the
cell draws on. The kinase is retained and nothing here supplies or retires
it, which stays with l03_agk.

Comparison, once execution returns: supply both glycerides and follow the
LPA, the phosphatidate, the ATP debit and free AGK, then raise the TIM22
hexamer so that l03_agk's complement formation competes for the same AGK
and watch both lipid products fall. The reverse run, withholding the
glycerides, should leave groove formation untouched, since this reaction
does not consume the enzyme.

Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l03_agk import agk
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_gpat2 import lpa
from runs.contributions.l12_rmdn3 import outer as phosphatidate
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class GlycerideKinase(Component):
    source = (
        "Reactome R-HSA-5696074 with its references on human acylglycerol "
        "kinase, including PMID 15939762 and PMID 22284826 for the "
        "monoacylglycerol and diacylglycerol kinase activity. Direction "
        "and both substrates are measured; no rate is. Borrow this cell's "
        "1/(U² T) dilute kinase scale with ATP in the rate, and assume "
        "equal treatment of the two glycerides, which no constant here "
        "distinguishes. The enzyme is read and retained: l03_agk spends "
        "the same free pool for the TIM22 complement, and the cited human "
        "work finds the kinase activity dispensable for that role, so the "
        "two uses share one pool without this one consuming it. Mg2+ "
        "buffered and one ATP per phosphate, the phosphate staying on the "
        "lipid."
    )
    kinase: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    transfer = cycle(
        rate=activity * kinase * substrate * atp,
        per_cycle=[move(1, substrate, product), move(1, atp, adp)],
        publish_extent=True,
    )


# Two substrate pools at the outer membrane, declared here with their
# policies. Both products, the enzyme and the nucleotides belong to
# l10_gpat2, l12_rmdn3, l03_agk and l10_exchange and stay there. Cytosol
# stands for the outer face of the mitochondrion, as in l10_gpat2.
mono = cell.stock(cytosol, "outer_mitochondrial_1_arachidonoylglycerol", U)
di = cell.stock(cytosol, "outer_mitochondrial_diacylglycerol", U)
parts: tuple[Component, ...] = (
    GlycerideKinase(kinase=agk, substrate=mono, product=lpa, atp=atp_c,
                    adp=adp_c).named("l06b_agk_monoacylglycerol_kinase"),
    GlycerideKinase(kinase=agk, substrate=di, product=phosphatidate, atp=atp_c,
                    adp=adp_c).named("l06b_agk_diacylglycerol_kinase"),
    *(
        Access(pool=pool).named(f"l06b_outer_glyceride_access_{i}")
        for i, pool in enumerate((mono, di))
    ),
)
start: dict[Stock, Quantity] = {mono: 0 * U, di: 0 * U}
