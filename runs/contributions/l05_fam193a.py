"""P78312 FAM193A. Holds mobile MDM4 and speeds its MDM2-dependent
tagging.

PMID 36897777 (Szwarc et al., Cell Rep 2023, human cell lines):
FAM193A associates with MDM2 and MDM4, MDM4 is more stable and p53
responses weaker without it. The route by which it destabilizes MDM4
is not established there. Assumed route here: FAM193A-bound MDM4 is
a better client of the MDM2 tagging already in l09_usp2, and FAM193A
is released on transfer. This is a hypothesis consistent with the
direction shown, not a measured mechanism.

Limiting subunit: free FAM193A, one per MDM4. Changed amounts:
mobile MDM4 falls faster, tagged MDM4 rises and competes with tagged
MDM2 for USP2a and USP7 editing, and the charged ubiquitin donor and
proteasome slots shared across cytosolic ligases are drawn sooner.
At a fixed MDM4 cohort and mobile MDM2 vary FAM193A and compare MDM4
loss and MDM2 rescue. MDM4 is conserved over mobile + held + tagged
+ proteasome-bound + peptide equivalents. One donor package per
transfer, the ligase retained.

Not shown: the cell has no p53 repression by MDM4, so the gain in
p53 activity reported in the source cannot appear here. Assumed:
1/(U T) binding with 2 T residence, a threefold faster transfer than
the 1/(U² T) of unbound MDM4, a 0.2 U standing FAM193A pool with
10 T lifetime. Illustrative, not a prediction.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l09_fem1a import donor
from runs.contributions.l09_turnover import Access
from runs.contributions.l09_usp2 import client as mdm4, marked, mobile as mdm2
from runs.contributions.l12_pdgfra import EffectorBinding
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Mdm4Hold(EffectorBinding):
    source = "PMID 36897777 association. Assumed 1:1, 1/(U T) capture and 0.5/T escape."


class AssistedTagging(Component):
    source = (
        "Assumed. Threefold the unassisted MDM2 to MDM4 transfer of "
        "l09_usp2, standing for the reported destabilization. One "
        "precharged package per client. FAM193A returns on transfer."
    )
    ligase: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    complexed: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    transfer = parameter(3 / (U * U * T), nonnegative=True)
    tag = cycle(
        rate=transfer * ligase * donor * complexed,
        per_cycle=[spend(1, donor), spend(1, complexed), form(1, adaptor), form(1, tagged)],
        publish_extent=True,
    )


adaptor = cell.stock(cytosol, "free_fam193a", U)
held = cell.stock(cytosol, "fam193a_mdm4", U)
parts: tuple[Component, ...] = (
    Mdm4Hold(site=adaptor, free=mdm4, bound=held).named("l05_fam193a_mdm4_hold"),
    AssistedTagging(ligase=mdm2, donor=donor, complexed=held, adaptor=adaptor,
                    tagged=marked).named("l05_fam193a_assisted_tagging"),
    # Binding and loss draw on free FAM193A; escape and tagging on the complex.
    Access(pool=adaptor).named("l05_free_fam193a_access"),
    Access(pool=held).named("l05_fam193a_mdm4_access"),
    synthesis(adaptor, 0.02 * U / T, source="Assumed standing supply for a broadly expressed protein. No Translation exists."),
    degradation(adaptor, 0.1 / T, source="Assume 10 T free lifetime, protected while bound."),
)
# Free FAM193A at its supply balance, 0.02 U/T over 0.1/T.
start: dict[Stock, Quantity] = {adaptor: 0.2 * U, held: 0 * U}
