"""Human-GEM 2.2.0 MAR01670 (CC BY 4.0), RHEA:14002, Q14032.
Retain stoichiometry but use peroxisomes for the hepatocyte context:
PMID 17256745 localized endogenous human BAAT there. Cytosolic
glycine can reach this reaction through PXMP2. No implicit bile
salt export. Compare glycine available to SHMT1 and CoA for ACAA1
across local choloyl-CoA inputs. Each conjugate takes one
glycine nitrogen and releases one CoA from the input thioester.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l08_acot4 import coa
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_agxt import gly, peroxisome
from runs.contributions.l01_naa80 import coa as free_coa
from runs.contributions.l05_dtd1 import amp, ppi
from runs.contributions.l10_exchange import atp_c
from runs.contributions.l10_sult2a1 import glca
from runs.contributions.l11_gba2 import acid
from runs.expression_inventory import cytosol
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
    third: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    activity = parameter(1 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    _fraction = donor / (half + donor + alternative + third) * acceptor / (half + acceptor)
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

class BileAcidLigase(Component):
    source = (
        "Human-GEM 2.2.0 MAR01844 (CC BY 4.0), PMID 11980911. "
        "Split net conjugation at the thioester. Assign ER-face "
        "C24 activation to human SLC27A5 (S27A5_HUMAN), assuming "
        "lithocholate access and FATP4 low-load scale 1/(U³ T). "
        "Mg and protons buffered."
    )
    ligase: Stock = reads_amount(U)
    bile: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    ester: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    rate = parameter(1 / (U * U * U * T), nonnegative=True)
    charge = cycle(rate=rate * ligase * bile * carrier * donor,
                   per_cycle=[move(1, bile, ester), spend(1, carrier),
                              move(1, donor, spent), form(1, phosphate)], publish_extent=True)


# Assume rapid access to BAAT and return of GLCA and carrier to the
# cytosolic side for this optional reconjugation cohort. Net accounting
# across the interface only, no transport mechanism or free peroxisomal
# CoA production assigned. Compare SULT2A1 use and bound CoA at fixed
# GBA2 input as glycine availability varies. One AMP and PPi per ester.
ligase = cell.stock(cytosol, "er_active_slc27a5", U)
litho = cell.stock(cytosol, "lithocholoyl_coa", U)
parts: tuple[Component, ...] = (
    BileAcidLigase(ligase=ligase, bile=acid, carrier=free_coa, ester=litho,
                   donor=atp_c, spent=amp, phosphate=ppi),
    *(BileAcidConjugation(enzyme=active, donor=d, alternative=a, third=b, acceptor=gly,
                          product=p, carrier=c).named("baat_" + label)
      for d, a, b, p, c, label in (
          (choloyl, cheno, litho, glycocholate, coa, "choloyl"),
          (cheno, choloyl, litho, gcdca, coa, "chenodeoxycholoyl"),
          (litho, choloyl, cheno, glca, free_coa, "lithocholoyl"),
      )),
    Access(pool=gly).named("peroxisomal_glycine_access"),
    synthesis(active, 0.02 * U / T, source="Assume mature supply balances 1 U."),
    degradation(active, 0.02 / T, source="Borrow illustrative AGXT residence of 50 T."),
    synthesis(ligase, 0 * U / T, source="Optional liver-specific ER ligase pulse."),
    degradation(ligase, 0.05 / T, source="Assume 20 T active lifetime."),
)
start: dict[Stock, Quantity] = {
    active: 1 * U, choloyl: 0 * U, glycocholate: 0 * U, cheno: 0 * U, gcdca: 0 * U,
    ligase: 0 * U, litho: 0 * U,
}
