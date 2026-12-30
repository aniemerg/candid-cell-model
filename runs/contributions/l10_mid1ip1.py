"""Q9NPA3 and Q92748. Free MIG12 is what activates ACC1; THRSP hides it.

R-HSA-75851 names MID1IP1 (MIG12) and THRSP (Spot14) as regulators of
the ACC1 carboxylation that l05_acaca already carries out. That module
counts a catalytic site rather than a filament and assumes
citrate-permissive sites, so the polymer level of control was missing.
This file owns the two regulators and the complex between them; the
activation itself is applied in l05_acaca, which reads the free MIG12
declared here. Nothing here imports that module, so the dependency runs
one way.

Measured. Kim, Moon, Park, Cheng, Kwon and Horton 2010, Proc Natl Acad
Sci USA 107(21):9626-31, doi:10.1073/pnas.1001292107, PMID 20457939:
MIG12 is a 22 kDa cytosolic protein that binds ACC and lowers the
citrate threshold for activation from the supraphysiological range
(above 5 mM) into the physiological one (below 1 mM); recombinant MIG12
induced ACC polymerization by nondenaturing gels, FPLC and electron
microscopy and raised ACC activity more than 50-fold in the presence of
1 mM citrate, and liver overexpression induced polymerization, raised
fatty acid synthesis and produced fatty liver. Park, Hwang, Makishima
and colleagues 2013, J Mol Recognit 26(12):679-88,
doi:10.1002/jmr.2313, PMID 24277613: the Spot14/Mig12 heterocomplex
restrains citrate-induced polymerization and catalytic function and
prevents the nucleation step, shown on human ACC2, with both proteins
identified as regulators targeting ACC1. So Spot14 acts here by taking
MIG12 out of circulation rather than by touching the carboxylase.

Assumed. The association and dissociation of the heterocomplex, with a
1/(U T) capture and 0.2/T release giving a 5 T complex residence, are
illustrative: neither paper reports an affinity for the human pair. The
two regulator amounts are an optional lipogenic cohort, starting at 0 U
with no effective synthesis, which is an unassigned state and not a
claim that either protein is absent; THRSP is thyroid-hormone responsive
and MIG12 rises with lipogenic induction, neither of which this cell
represents. One MIG12 and one THRSP per complex is the minimum reading
of a heterocomplex, and the oligomeric forms both papers mention are
not resolved.

What another component sees. Free MIG12 raises ACC1 carboxylation in
l05_acaca, so malonyl-CoA rises, and that pool is what FASN and the ER
elongases spend in l02_fasn, l05_adrenoyl, l05_erucoyl and
l10_docosatetraene, and what MLYCD removes in l10_mlycd. Raising THRSP
at fixed MIG12 moves the free regulator into the complex and takes that
activation away again, which is the comparison to run. The citrate
dependence is applied in l05_acaca against the cytosolic citrate pool
l03_slc25a1 owns, so the ATP-citrate route into lipogenesis and this
regulator meet there. Implemented and parsed only, not exercised.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_turnover import shared_draws
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SpotHeterocomplex(Component):
    source = (
        "PMID 24277613 sequestration of MIG12 by Spot14 in a "
        "heterocomplex. Assume one of each per complex, mass-action "
        "capture at 1/(U T) and a 5 T residence, with no measured "
        "affinity for the human pair. Protons and water are not involved."
    )
    promoter: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    complexed: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.2 / T, nonnegative=True)
    associate = cycle(
        rate=capture * promoter * partner,
        per_cycle=[move(1, promoter, complexed), spend(1, partner)], publish_extent=True,
    )
    dissociate = cycle(
        rate=release * complexed,
        per_cycle=[move(1, complexed, promoter), form(1, partner)], publish_extent=True,
    )


mig12 = cell.stock(cytosol, "free_mid1ip1", U)
spot14 = cell.stock(cytosol, "free_thrsp", U)
pair = cell.stock(cytosol, "thrsp_mid1ip1", U)
route = SpotHeterocomplex(promoter=mig12, partner=spot14, complexed=pair).named(
    "l10_mid1ip1_heterocomplex"
)
parts: tuple[Component, ...] = (
    route,
    *(part for stock, label in ((mig12, "MID1IP1"), (spot14, "THRSP")) for part in (
        synthesis(stock, 0 * U / T, source=f"Optional lipogenic {label} cohort."),
        degradation(stock, 0.05 / T, source=f"Assume a 20 T {label} lifetime; none measured here."),
    )),
    # The complex is not degraded: its 5 T residence is far shorter than
    # the assumed 20 T protein lifetime, so loss is taken on the free forms.
)
# Vary THRSP at fixed MIG12 and compare ACC1 extent in l05_acaca and the
# malonyl-CoA that FASN and the elongases then spend.
start: dict[Stock, Quantity] = {mig12: 0 * U, spot14: 0 * U, pair: 0 * U}

parts = (*parts, *shared_draws(mig12, spot14))
