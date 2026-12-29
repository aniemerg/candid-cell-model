"""Calponin-1 coats thin filament actin that other routes need.

P51911 (UniProtKB 2026_04) CNN1, calponin-1: function lead "thin
filament-associated protein that is implicated in the regulation and
modulation of smooth muscle contraction"; GO:0051015 enables actin
filament binding (IBA); GO:0005856 located_in cytoskeleton (IDA,
PMID:8616889). The binding line is an ancestral inference and the
localization line is a direct observation, so what is coded is the one
contact both agree on, calponin on filamentous actin, and nothing is
asserted about contraction force.

What changes over time, and what another component sees. A free calponin
cohort and a coated state. The actin it coats is the shared filament
cohort of runs.contributions.destinations, the same polymer that the
tropomodulin pointed-end caps of l01_tmod2, l12_tmod1, l01_tmod3 and
l12_tmod4 mask three subunits of, that SYN1 bundling in l01_syn1 pairs two
segments of, and that the beta-IPP and actinin crosslinks of
l01_parvb_actinin consume. Subunits under a calponin coat are not
available to any of them while the coat lasts, and release returns every
subunit whole, so this is a competition for an existing shared quantity
and not a new pool. The filament cohort keeps its owner's declaration and
its single shared allocation, and gets no policy here.

What is deliberately left out. Calponin's reported effect on smooth muscle
is the inhibition of the actomyosin MgATPase, and that inhibition is
relieved when the protein is phosphorylated in its actin-binding region.
Neither is coded: this cell has a smooth myosin dimer and its RLC
phospho-states in l03_mylk, l02_mypt1 and l01_limch1, but no owner for a
smooth actomyosin ATPase cycle for a coat to inhibit, and this record
names no kinase for the release. Masking the actin rather than scaling
someone else's rate is the connected part that can be supported now, and
the ATPase step is the obvious next one; leaving it out records it as
missing rather than as zero.

Units and provenance. Measured, recorded and not converted: CNN1 1.21e5
total copies per primary human hepatocyte (Niu et al., PMID:35579278, EV2
Tab3 row 4602, median of three). This cell has no copies-per-U conversion,
the measurement is whole-cell in a tissue that is not smooth muscle, and
the polymer-bound fraction is unresolved, so the number only supports
modeling a present rather than an absent cohort and the supply below is
left optional. Borrowed: the 1/(U T) two-body association and the 0.25/T
release of the tropomodulin coats on this same polymer, so a revision
there reaches this contact too. Assumed: two actin subunits per calponin,
which is the in vitro stoichiometry's lower end as a limiting case and is
not resolved by either reference here; and the effective supply and loss,
since CNN1 has no transcript in this cell.

Illustrative comparison, not a prediction. With the filament cohort
supplied, raise CNN1 from zero and compare coated subunits, the
tropomodulin capped triplets, the SYN1 bundles and the actinin crosslinks
at fixed inputs. Implemented and parse-checked only; not imported,
compiled or exercised in any run.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend,
)
from runs.contributions.destinations import filament
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CalponinCoat(Component):
    source = (
        "P51911 function lead and GO:0051015 give the contact, with no "
        "rate, affinity or resolved stoichiometry. Borrow the 1/(U T) "
        "encounter and the 0.25/T release that the tropomodulin coats use "
        "on this polymer, and assume two actin subunits per calponin. The "
        "coated state is a dead end on purpose: the reported consequence "
        "is an inhibition of a cycle this cell does not yet own, so the "
        "modeled effect is the withholding of the subunits, and every one "
        "returns on release."
    )
    coat: Stock = reads_amount(U)
    actin: Stock = reads_amount(U)
    coated: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.25 / T, nonnegative=True)
    cover = cycle(rate=association * coat * actin,
                  per_cycle=[move(1, coat, coated), spend(2, actin)], publish_extent=True)
    uncover = cycle(rate=off * coated,
                    per_cycle=[move(1, coated, coat), form(2, actin)])


free = cell.stock(cytosol, "free_cnn1", U)
coated = cell.stock(cytosol, "cnn1_actb_pair", U)
# Owned here: both pools, one supply, one loss, and the one policy the free
# cohort needs because coating and the loss both spend it.
parts: tuple[Component, ...] = (
    CalponinCoat(coat=free, actin=filament, coated=coated).named("l12_cnn1_actin_coat"),
    Access(pool=free).named("l12_free_cnn1_access"),
    synthesis(free, 0 * U / T, source="Optional smooth muscle CNN1 supply, raised by the comparison."),
    degradation(free, 0.05 / T, source="Assumed 20 T free lifetime, as the other optional coats."),
)
# Count one calponin across free and coated, and two ACTB equivalents per
# coated state together with the caps, bundles and crosslinks on the same
# cohort.
start: dict[Stock, Quantity] = {free: 0 * U, coated: 0 * U}
