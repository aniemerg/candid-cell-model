"""Human-GEM 2.2.0 MAR01670 (CC BY 4.0), RHEA:14002, Q14032.
Retain stoichiometry but use peroxisomes for the hepatocyte context:
PMID 17256745 localized endogenous human BAAT there. Cytosolic
glycine can reach this reaction through PXMP2. No implicit bile
salt export. Compare glycine available to SHMT1 and CoA for ACAA1
across local choloyl-CoA inputs. Each conjugate takes one
glycine nitrogen and releases one CoA from the input thioester.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l08_acot4 import coa
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_agxt import gly, peroxisome
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class BileAcidConjugation(Component):
    source = (
        "Assume shared donor and glycine half scales of 1 U for "
        "BAAT. One donor at 1 U gives half the AGXT export scale "
        "at unit glycine and enzyme. No donor preference inferred. Hepatocyte half-lives 317 and 334 h (PMID "
        "29449567 Data 2 row 6761) lack a mapping to model T."
    )
    enzyme: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    alternative: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    activity = parameter(1 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    _fraction = donor / (half + donor + alternative) * acceptor / (half + acceptor)
    transfer = cycle(rate=activity * enzyme * _fraction,
                     per_cycle=[move(1, donor, carrier), move(1, acceptor, product)],
                     publish_extent=True)


active = cell.stock(peroxisome, "active_baat", U)
choloyl = cell.stock(peroxisome, "choloyl_coa", U)
glycocholate = cell.stock(peroxisome, "glycocholate", U)
# Human-GEM 2.2.0 MAR01722 (CC BY 4.0), RHEA:49789, PMIDs 12810727
# and 6884990. Same localization choice as above. At fixed total
# donor compare product partitioning with total CoA recovery.
cheno = cell.stock(peroxisome, "chenodeoxycholoyl_coa", U)
gcdca = cell.stock(peroxisome, "glycochenodeoxycholate", U)
parts: tuple[Component, ...] = (
    BileAcidConjugation(enzyme=active, donor=choloyl, alternative=cheno, acceptor=gly,
                        product=glycocholate, carrier=coa).named("baat_choloyl"),
    BileAcidConjugation(enzyme=active, donor=cheno, alternative=choloyl, acceptor=gly,
                        product=gcdca, carrier=coa).named("baat_chenodeoxycholoyl"),
    Access(pool=gly).named("peroxisomal_glycine_access"),
    synthesis(active, 0.02 * U / T, source="Assume mature supply balances 1 U."),
    degradation(active, 0.02 / T, source="Borrow illustrative AGXT residence of 50 T."),
)
start: dict[Stock, Quantity] = {active: 1 * U, choloyl: 0 * U, glycocholate: 0 * U, cheno: 0 * U, gcdca: 0 * U}
