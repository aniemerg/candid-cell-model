"""Q9UJM3 ERRFI1 (MIG6). Holds the EGF-bound EGFR dimer before
trans-phosphorylation.

PMID 18046415 (Zhang et al., Nature 2007; crystal structure, kinase
assays and cells): a MIG6 segment binds the kinase-domain surface that
one EGFR kinase needs to activate its partner, and inhibits EGFR
activity. Either kinase of a dimer can be the activator, so assume
two MIG6 per fully held dimer, lumped into one step. ERRFI1 is broadly
expressed and induced by mitogens. A small standing supply is assumed
and induction is left out, so feedback strength is underestimated.

Recruited partner: the ligand-bound dimer of l09_egf. Second steps
that lose it while held: tail marking toward the Cbl branch in
l09_egf, IRS2 marking in l08_egfr_irs2, FAM83B engagement in
l05_sack1b and the other readers of the dimer. At fixed EGF vary
MIG6 and compare marked receptor, IRS2 marking and PIP3. A held unit
counts two EGFR, two EGF and two MIG6. Binding uses no ATP.

Not modeled: accelerated internalization of held receptor, ERBB4,
the nuclear pool, and the CRIB-domain contact with Cdc42 behind the
GTPase activator annotation (TAS, PMID 10749885), which has no
demonstrated GAP chemistry to follow. Rates are assumed model scales.
Illustrative, not a prediction.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_egf import pair
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Mig6Hold(Component):
    source = (
        "PMID 18046415. Assume cooperative capture of two MIG6 at "
        "1/(U² T), as for paired coreceptors in l11_gdnf, and 2 T "
        "residence. A held dimer neither separates nor transfers "
        "phosphate until MIG6 leaves."
    )
    inhibitor: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=capture * dimer * inhibitor * inhibitor,
                 per_cycle=[move(1, dimer, held), spend(2, inhibitor)])
    unbind = cycle(rate=escape * held,
                   per_cycle=[move(1, held, dimer), form(2, inhibitor)])


inhibitor = cell.stock(cytosol, "free_errfi1", U)
held = cell.stock(cytosol, "errfi1_held_egf_egfr_dimer", U)
parts: tuple[Component, ...] = (
    Mig6Hold(inhibitor=inhibitor, dimer=pair, held=held).named("l05_errfi1_egfr_hold"),
    # Dimer capture and first-order loss both draw on free MIG6.
    Access(pool=inhibitor).named("l05_free_errfi1_access"),
    synthesis(inhibitor, 0.02 * U / T, source=(
        "Assumed basal supply, no Translation exists. Lumps expression "
        "at rest. Mitogen induction is not represented."
    )),
    degradation(inhibitor, 0.1 / T, source="Assume 10 T free lifetime, protected while bound."),
)
# Free MIG6 at its basal balance, 0.02 U/T over 0.1/T.
start: dict[Stock, Quantity] = {inhibitor: 0.2 * U, held: 0 * U}
