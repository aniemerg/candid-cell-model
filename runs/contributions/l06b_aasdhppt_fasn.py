"""The step that turns the apo dimer l02_fasn supplies into the one that works.

R-HSA-199202, "Phosphopantetheine conjugation of the ACP domain of FAS", in
Vitamin B5 metabolism, with AASDHPPT Q9NRN7 as the catalyst group. l02_fasn
already distinguishes the two forms. It declares apo_fasn_dimer and
active_fasn_dimer, supplies the apo one at 0.05 U/T with the note "Assume
dimer supply before AASDHPPT maturation", runs palmitate synthesis from the
active one, and retires the active one. What it does not have is anything
that turns the first into the second. So the apo pool fills and never
empties, the active pool has a loss and no source and can only decay away
from its starting amount, and the enzyme that makes fatty acid is
disconnected from the enzyme that is being supplied. This is the missing
link, and it is this claim's reaction.

The question in two parts. Enzyme and form: AASDHPPT, the human
phosphopantetheinyl transferase, acting on the apo ACP domain of the FAS
dimer; and the form is the whole point, because apo and holo FAS differ by
one prosthetic arm and nothing else. Downstream, what distinguishes the
holo form is that it alone has the thiol the growing chain is tethered to,
so only it runs l02_fasn's palmitate synthesis. Apo FAS is complete,
folded, dimeric and inert. Everything that reads palmitate from l02_fasn
now reads it through this step, and so through the CoA pool that supplies
the arm.

That CoA dependence is the second thing worth having. Every arm installed
costs one coenzyme A, taken whole: the transferase moves the
4'-phosphopantetheine from CoA to the serine and leaves the adenosine
3',5'-bisphosphate behind. So FAS activation competes for the same
cytosolic CoA that acyl transfer reactions across the cell release and
spend, and in particular the CoA that FAS itself gives back, eight per
palmitate, now partly returns to activating more FAS. One cofactor serves
as both the arm's source and the chain's carrier.

Evidence
- The event's reference, PMID 12815048, on the human phosphopantetheinyl
  transferase that activates the acyl carrier protein domain of fatty acid
  synthase. The content used is the reaction the event names: the
  4'-phosphopantetheine moiety is transferred from coenzyme A to the ACP
  serine, with adenosine 3',5'-bisphosphate released. No rate is taken from
  it, and no AASDHPPT abundance is given in the packet for this event.
- l02_fasn owns both FAS states, the apo supply, the active loss and the
  palmitate reaction, and names this maturation in its own source line.
  None of that is redeclared; this module only adds the transition and the
  enzyme that catalyses it.
- l01_naa80 owns the cytosolic coenzyme A pool, which FAS fills as it
  releases its carriers and which many acyl transfer reactions in this cell
  exchange.

Measured, borrowed, assumed
- Measured: that AASDHPPT performs this transfer on the FAS ACP domain and
  that coenzyme A is the donor.
- Borrowed: this cell's 1/(U² T) dilute scale for a transferase acting on
  a protein substrate and a small-molecule donor together; the 20 T active
  lifetime l02_fasn gives its own enzyme, for want of anything specific.
- Assumed: a 1 U AASDHPPT cohort with a balanced supply. No copy number or
  half-life for this enzyme is carried here, so the amount is a
  placeholder; what it is meant to express is that the transferase is
  present and not itself the bottleneck, so that CoA and the apo dimer are.
  One arm per dimer is also assumed: the FAS homodimer has two ACP domains
  and this cell counts the dimer as one unit, so a fully loaded dimer and a
  half-loaded one are not distinguished, and a single transfer makes the
  unit active. Resolving the half-loaded state would need l02_fasn to count
  ACP domains rather than dimers.
- Magnesium, which the transferase needs, is buffered as every divalent
  cofactor in these modules is.
- A ledger, not a metabolite with a fate: the adenosine 3',5'-bisphosphate
  released is counted into its own pool and nothing consumes it. The
  bisphosphate nucleotidase that would recycle it is not in this cell, so
  the pool is a count of arms installed rather than a feed, and it is
  declared that way rather than quietly dropped.

Material and what another component sees
One apo dimer and one coenzyme A go in; one active dimer and one adenosine
3',5'-bisphosphate come out, and the transferase is retained. Nothing is
created: the arm that appears on FAS is the arm that left the CoA. The apo
pool now drains instead of filling, the active pool now has the source its
loss implies, and palmitate output becomes a function of CoA supply and of
this transferase rather than of a starting amount.

Change made in another owner's file: l01_naa80 now shares the cytosolic
coenzyme A pool, since this transfer spends it alongside the reactions that
exchange it, and a pool more than one component spends needs one ceiling,
declared with the stock.

Comparison, once execution returns: with malonyl-CoA and NADPH supplied,
start from the apo dimer alone and follow apo and active FAS, coenzyme A,
the bisphosphate ledger and palmitate, with AASDHPPT present and absent.
Absent, palmitate should stop once the initial active dimer decays, which
is the dependency this adds. Then starve coenzyme A and watch activation
and chain elongation compete for it.

Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l01_naa80 import coa
from runs.contributions.l02_fasn import active, apo
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PantetheinylTransfer(Component):
    source = (
        "Reactome R-HSA-199202 with its reference PMID 12815048 on the "
        "human phosphopantetheinyl transferase that activates the FAS ACP "
        "domain: the 4'-phosphopantetheine arm comes from coenzyme A and "
        "adenosine 3',5'-bisphosphate is left. Direction and stoichiometry "
        "are measured; no rate is, so borrow this cell's 1/(U² T) dilute "
        "scale for a transferase with a protein substrate and a "
        "small-molecule donor. The transferase is read and retained. One "
        "transfer makes the unit active, because l02_fasn counts dimers "
        "and not the two ACP domains in one. Magnesium buffered."
    )
    transferase: Stock = reads_amount(U)
    apo: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    holo: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    load = cycle(
        rate=activity * transferase * apo * donor,
        per_cycle=[spend(1, apo), spend(1, donor), form(1, holo), form(1, released)],
        publish_extent=True,
    )


# The transferase and the leaving group. Both FAS states and the coenzyme A
# pool belong to l02_fasn and l01_naa80 and keep their supplies and losses.
transferase = cell.stock(cytosol, "active_aasdhppt", U)
released = cell.stock(cytosol, "adenosine_3_5_bisphosphate", U)
parts: tuple[Component, ...] = (
    PantetheinylTransfer(transferase=transferase, apo=apo, donor=coa, holo=active,
                         released=released).named("l06b_aasdhppt_fasn_activation"),
    synthesis(transferase, 0.05 * U / T, source=(
        "Assume a balanced cohort at 1 U. No abundance or half-life for "
        "AASDHPPT is carried here, so this says only that the transferase "
        "is present and is not meant to be the bottleneck."
    )),
    degradation(transferase, 0.05 / T, source=(
        "Borrow the 20 T active lifetime l02_fasn gives its own enzyme."
    )),
)
start: dict[Stock, Quantity] = {transferase: 1 * U, released: 0 * U}
