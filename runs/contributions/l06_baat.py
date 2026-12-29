"""Human-GEM 2.2.0 MAR01670 (CC BY 4.0), RHEA:14002, Q14032.
Retain stoichiometry but use peroxisomes for the hepatocyte context:
PMID 17256745 localized endogenous human BAAT there. Cytosolic
glycine can reach this reaction through PXMP2. No implicit bile
salt export. Compare glycine available to SHMT1 and CoA for ACAA1
across local choloyl-CoA inputs. Each glycocholate takes one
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
        "Assume dilute net turnover 0.25/(U² T) for local active "
        "BAAT and two substrates, half the AGXT glycine export scale "
        "at unit inputs. Hepatocyte half-lives 317 and 334 h (PMID "
        "29449567 Data 2 row 6761) lack a mapping to model T."
    )
    enzyme: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    activity = parameter(0.25 / (U * U * T), nonnegative=True)
    transfer = cycle(rate=activity * enzyme * donor * acceptor,
                     per_cycle=[move(1, donor, carrier), move(1, acceptor, product)],
                     publish_extent=True)


active = cell.stock(peroxisome, "active_baat", U)
choloyl = cell.stock(peroxisome, "choloyl_coa", U)
glycocholate = cell.stock(peroxisome, "glycocholate", U)
parts: tuple[Component, ...] = (
    BileAcidConjugation(enzyme=active, donor=choloyl, acceptor=gly, product=glycocholate, carrier=coa),
    Access(pool=gly).named("peroxisomal_glycine_access"),
    synthesis(active, 0.02 * U / T, source="Assume mature supply balances 1 U."),
    degradation(active, 0.02 / T, source="Borrow illustrative AGXT residence of 50 T."),
)
start: dict[Stock, Quantity] = {active: 1 * U, choloyl: 0 * U, glycocholate: 0 * U}
