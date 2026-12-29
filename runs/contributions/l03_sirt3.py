"""Q9NTG7 RHEA:43636. Matrix ACSS1 is historically called AceCS2.

PMID 16788062 supports activation by deacetylation. PMID 19535340
reports NAD Km 600 micromolar for recombinant human SIRT3(118-399)
in peptide deacetylation, and a structure with an AceCS2 peptide.
No transfer of that concentration to U, or of histone delactylation
data to ACSS1. Model a pre-acetylated ACSS1 cohort. Matrix acetate is
a defined pulse, separate from the unspecified ALDH2 carboxylate.
One acetate plus one CoA supplies the existing citrate synthase pool.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs.contributions.l03_oxidation import nad
from runs.contributions.l03_pdk4 import acetyl_coa, coa
from runs.contributions.l03_rars2 import amp, ppi
from runs.contributions.l05_sirt4 import nam
from runs.contributions.l10_exchange import atp_m
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AcetateActivation(Component):
    source = (
        "Assume independent half-saturation at 1 U acetylated ACSS1 "
        "and NAD, buffered water, and negligible reacetylation. Choose "
        "0.4/T saturated turnover to match 0.1 U/T SIRT4 removal at "
        "unit inputs. EC 6.2.1.1 ATP to AMP, borrowing the matrix "
        "ligase scale of 0.1/T per enzyme at unit substrates."
    )
    sirt: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    nicotinamide: Stock = reads_amount(U)
    acetyl_adpr: Stock = reads_amount(U)
    acetate: Stock = reads_amount(U)
    coa: Stock = reads_amount(U)
    acetyl: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    amp: Stock = reads_amount(U)
    ppi: Stock = reads_amount(U)
    turnover = parameter(0.4 / T, nonnegative=True)
    activity = parameter(0.1 / (U * U * U * T), nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    access = share(inactive, capacity=limit * inactive, grant=proportional)
    deacetylate = cycle(
        rate=turnover * sirt * inactive / (1 * U + inactive) * donor / (1 * U + donor),
        per_cycle=[spend(1, inactive), spend(1, donor), form(1, active),
                   form(1, nicotinamide), form(1, acetyl_adpr)], publish_extent=True,
    )
    ligate = cycle(
        rate=activity * active * acetate * coa * atp,
        per_cycle=[spend(1, acetate), spend(1, coa), spend(1, atp),
                   form(1, acetyl), form(1, amp), form(1, ppi)], publish_extent=True,
    )


sirt, inactive, active, acetate, acetyl_adpr = (
    cell.stock(matrix, name, U) for name in (
        "active_sirt3", "acetylated_acss1", "active_acss1", "acetate", "acetyl_adp_ribose",
    )
)
activation = AcetateActivation(sirt=sirt, inactive=inactive, active=active, donor=nad,
                               nicotinamide=nam, acetyl_adpr=acetyl_adpr, acetate=acetate,
                               coa=coa, acetyl=acetyl_coa, atp=atp_m, amp=amp, ppi=ppi)
parts: tuple[Component, ...] = (
    activation,
    synthesis(sirt, 0.1 * U / T, source="Balance unit mature SIRT3 import."),
    synthesis(active, 0.05 * U / T, source="Assume basal arrival of functional ACSS1 at 1 U."),
    degradation(sirt, 0.1 / T, source="Borrow SIRT4 mean lifetime of 10 T."),
    degradation(inactive, 0.05 / T, source="Assume GLUD1 lifetime for both ACSS1 forms."),
    degradation(active, 0.05 / T, source="Assume GLUD1 lifetime for both ACSS1 forms."),
)
start: dict[Stock, Quantity] = {
    sirt: 1 * U, inactive: 0 * U, active: 1 * U, acetate: 0 * U, acetyl_adpr: 0 * U,
}
