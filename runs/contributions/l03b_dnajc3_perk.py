"""DNAJC3 (P58IPK) holds active PERK in an inactive complex.

OPR-Q13217-Q9NZJ5 is a signed edge; the step comes from the cited record.
van Huizen et al. 2003, J Biol Chem 278:15558-15564, PMID 12446838, report
that P58IPK (DNAJC3, Q13217) binds the PERK (EIF2AK3, Q9NZJ5) kinase domain
and inhibits PERK-dependent eIF2 alpha phosphorylation, so the negative sign
is a stoichiometric inhibitory association, not a covalent modification and
not proteolysis. The second record (PMID 25329545) concerns DNAJC3 loss and
is consistent in direction. Measured: the partners, the inhibitory direction,
the association with the kinase domain, and the DNAJC3 half-life used below.
Assumed: association and dissociation constants, and one DNAJC3 per kinase.

Topology, stated rather than hidden: DNAJC3 has since been described as a
largely ER-lumenal J protein, which cannot reach the cytosol-facing kinase
domain, and that pool's client is BiP. The interaction this file models is
the one the cited record describes, with the PERK kinase domain, so the
inhibitory pool is placed in the cytosol compartment alongside the PERK
stock of runs.contributions.l06_perk. The lumenal co-chaperone pool is not
modeled and no claim is made that the two are one pool.

What changes over time: active, cytosol-facing PERK is sequestered into a
DNAJC3 complex and released again, so the catalytically available kinase
falls while the total is conserved. What another component sees:
runs.contributions.l06_perk reads er_active_eif2ak3 to phosphorylate spent
eIF2 into the phospho pool owned by runs.contributions.l01_hri, which is
where eIF2B sequestration and ternary complex supply are decided, so less
free kinase means less phospho-eIF2 and less translational restraint.
runs.contributions.l03_perk_reset draws on the same kinase pool through
PTP1B, and already carries the one allocation policy for it, so this file
imports the stock and adds no policy of its own. Material is accounted by
holding the kinase in the complex rather than destroying it, and the
inhibitor is returned on release.

The complex is retired at the kinase's own lifetime rather than being made
immortal, which keeps the PERK balance closed with the degradation that
l06_perk and l03_perk_reset apply to their own forms.

Note on exercise: l06_perk supplies no active PERK unless a cohort does, so
this route carries flux only where the kinase is present. Rates are products
of pools and nothing divides by a pool that can empty.

Implemented and not executed in this run.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_turnover import shared_draws
from runs.contributions.l06_perk import active
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Dnajc3Inhibition(Component):
    """Reversible capture of the active kinase by DNAJC3.

    No Kd or on-rate for the P58IPK-PERK pair was located. The association
    constant borrows the dilute 1/(U*T) slope that l03_perk_reset uses for
    the other negative regulator of this same kinase, so the two regulators
    are compared on one scale. Dissociation at 0.2/T is assumed, giving a
    5 T mean residence, long enough that capture reduces output rather than
    merely buffering it. Inhibition is treated as complete while bound: the
    record shows reduced eIF2 alpha phosphorylation, not a partial rate, so
    this overstates the effect if the complex retains any activity.
    """

    inhibitor: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    dissociation = parameter(0.2 / T, nonnegative=True)
    capture = cycle(
        rate=association * inhibitor * kinase,
        per_cycle=[move(1, kinase, bound), spend(1, inhibitor)],
        publish_extent=True,
    )
    release = cycle(
        rate=dissociation * bound,
        per_cycle=[move(1, bound, kinase), form(1, inhibitor)],
        publish_extent=True,
    )


inhibitor = cell.stock(cytosol, "free_dnajc3", U)
bound = cell.stock(cytosol, "dnajc3_eif2ak3", U)

# Measured loss: Mathieson et al. 2018, PMID 29449567, Data 2, non-dividing
# primary human hepatocytes, gene level, DNAJC3 Q13217 66.085 h and 60.343 h
# (row 1282); mean 63.214 h. Mapped to this cell's clock at the 10 min/T
# used by l03_slc25a13, that is 379.3 T, so ln(2)/379.3 T = 0.00183/T. The
# tissue is hepatocyte and the measurement is gene level, so it does not
# distinguish the lumenal from the cytosol-facing form. Nothing else in the
# cell supplies or retires DNAJC3, so these are its one owner each, and the
# supply absorbs transcription, translation and localization. It balances
# 1 U of free inhibitor at steady state; the U mapping is assumed.
dnajc3_loss = 0.693147 / (379.284 * T)
parts: tuple[Component, ...] = (
    Dnajc3Inhibition(inhibitor=inhibitor, kinase=active, bound=bound).named("l03b_dnajc3_perk_capture"),
    synthesis(inhibitor, dnajc3_loss * (1 * U), source="Balance 1 U free DNAJC3 against the measured loss."),
    degradation(inhibitor, dnajc3_loss, source="Hepatocyte DNAJC3 half-life above, mapped at 10 min/T."),
    degradation(bound, 0.1 / T, source="Retire the complex at the active PERK lifetime of l06_perk."),
)
# Compare phospho-eIF2 accumulation and eIF2B capture in l01_hri at equal
# active PERK input with the inhibitor at 0 versus 1 U, and against the
# PTP1B route of l03_perk_reset. Bound kinase counts toward the PERK
# balance. Not run here.
start: dict[Stock, Quantity] = {inhibitor: 1 * U, bound: 0 * U}

parts = (*parts, *shared_draws(inhibitor, bound))
