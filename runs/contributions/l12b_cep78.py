"""Which client CEP78 protects, and what keeping it alive holds in place.

Q5JTW2 (CEP78), a centriole wall protein of mature centrioles that
regulates centriole and cilia biogenesis, with negative regulation of
protein ubiquitination by direct assay and activity at the centrosome
(both IDA from PMID 28242748). The entry's function and its references
place CEP78 on the ubiquitin ligase that acts at the distal centriole
rather than on the substrate: what it does is hold the ligase back, so
the client it protects is the distal cap that ligase would otherwise
have tagged.

The client, and where it already lives. l12_cp110 builds that cap and
its disposal: a phosphorylated distal cap is ubiquitinated by an
effective ligase activity, delivered to the proteasome and processed to
fragments, and its own comment says the identity of the active ligase
is left unresolved. That effective activity is the handle this record
speaks to, and CEP78 is modeled as a reversible contact on it: a
sequestered unit is not tagging anything, so less cap is marked, the
cap lives longer, and the distal centriole stays capped. Nothing is
done to the cap itself, which matches a record that reports regulation
of ubiquitination and not of the substrate.

What that effective activity absorbs, and what is therefore assumed.
It stands for every ligase that marks this cap, so sequestering it
here is coarser than the record, which names a particular complex.
Until that complex is resolved as its own pool, the assumption is that
CEP78 withholds the whole effective activity rather than one ligase
among several, and the thing to do next is to resolve the ligase and
move this contact onto it. No change to the ligase's own catalytic
rate is claimed: the record reports negative regulation, and
withholding is the form of it that needs no magnitude.

What another component sees. Less tagging means less ubiquitinated cap,
fewer proteasome slots taken from every other client, fewer fragments,
and more phosphorylated cap retained, so the uncapping route of
l01_enkd1_uncap, which reads the marked and fragment pools along with
CEP97, sees the difference directly, and the capped distal centriole
that CEP290, NPHP5 and BBS2 entry wait on in l12_cp110 stays capped.
Running the other way, the sequestered activity returns when CEP78
falls, so this is a reversible brake and not a loss: the ligase keeps
its single supply and loss with l12_cp110, and this change adds the one
allocation policy that pool was missing there.

Units and provenance. Measured: the negative regulation of protein
ubiquitination and the centrosomal activity (PMID 28242748, both by
direct assay); the centriole wall localization and the role in
centriole and cilia biogenesis from the entry. Borrowed: 1/(U T)
association and 0.5/T release, a 2 T dwell, the cell's standard
two-body scale; two uses per T for a shared pool, through the
l12_cp110 default draw now applied to the ligase; a 10 T lifetime for
free CEP78, the scale that module uses for its own local factors.
Assumed: one ligase unit per CEP78, no catalytic change, and that the
contact is with the effective activity rather than a named complex. No
affinity, copy number or centriole length is claimed, and the mature
centriole wall is a localization stated here rather than a compartment.

Illustrative comparison, not a prediction. With the distal cap and
ligase pulse of l12_cp110 running, give CEP78 at 0, 0.5 and 1 U and
compare free and sequestered ligase, ubiquitinated cap, fragments,
retained phosphorylated cap and the proteasome slots the other clients
get back. Then raise the ligase supply to show that the brake is
competitive and can be overrun. Implemented and parse-checked only;
not exercised in any run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_cp110 import ligase
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class LigaseRestraint(Component):
    source = (
        "PMID 28242748 gives negative regulation of protein "
        "ubiquitination by CEP78 at the centrosome, with no affinity, "
        "stoichiometry or rate. Model it as a reversible contact that "
        "withholds the effective ligase activity of l12_cp110: a "
        "sequestered unit tags nothing, and the activity returns whole "
        "on release. Assume one unit per CEP78 and borrow the cell's "
        "standard 1/(U T) association with a 2 T dwell. No change to "
        "the ligase's catalytic rate is claimed, which is why no "
        "magnitude is needed."
    )
    factor: Stock = reads_amount(U)
    activity: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=association * factor * activity,
                 per_cycle=[spend(1, factor), move(1, activity, held)], publish_extent=True)
    leave = cycle(rate=off * held,
                  per_cycle=[move(1, held, activity), form(1, factor)])


factor = cell.stock(cytosol, "available_cep78", U)
held = cell.stock(cytosol, "cep78_restrained_ligase", U)
states = (factor, held)
parts: tuple[Component, ...] = (
    # CEP78 is claimed by the contact and by its own loss, so it takes the one
    # policy of this file. The effective ligase activity keeps the policy this
    # change adds to its owner l12_cp110 and its single supply and loss there;
    # it gains none here. The restrained state has one claim, its own release.
    Access(pool=factor).named("l12b_available_cep78_access"),
    LigaseRestraint(factor=factor, activity=ligase, held=held).named("l12b_cep78_ligase_restraint"),
    synthesis(factor, 0 * U / T,
              source="No CEP78 translation in the cell yet. Optional mature-centriole cohort; "
                     "zero unless a run supplies it, so existing cases are unchanged."),
    degradation(factor, 0.1 / T,
                source="No measured CEP78 half-life. Borrow the 10 T lifetime l12_cp110 uses "
                       "for its local factors. Restrained ligase is not retired through this "
                       "state, so sequestration also shelters it from its own loss."),
)
# Count one effective ligase unit across the free activity and the restrained
# state, and one CEP78 across its free pool and that state.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
