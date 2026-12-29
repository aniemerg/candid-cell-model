"""Cyclin D-CDK4 phosphorylates p107 and frees E2F4:DP1 from it.

Reactome R-HSA-1226095, nucleoplasm. PMID 7797074: cyclin D1/CDK4,
not cyclin E/CDK2, phosphorylates p107 in cells, and phosphorylated
p107 no longer associates with E2F-4. PMID 11884610: four sites,
T369, S640, S964 and S975, are phosphorylated efficiently by CDK4
and not CDK2, and p107 lacking all four is not inactivated by cyclin
D1/CDK4. CDK4 is the catalytic subunit. The D cyclin targets it.

Depleted pool. The p107:E2F4:DP1 module of l07_smad_rbl1_myc. With
active kinase less module is left for SMAD3:SMAD4, so fewer silent
MYC sites form and the MYC slot returns to its activators.
Released material. E2F4:DP1 rejoins the shared pair pool, where
Multicilin, GMNC or unphosphorylated p107 can take it again.
Phosphorylated p107 cannot rebind until its phosphates are removed.

Supply E2F4:DP1 and a TGFBR1 pulse, then compare 0 and 0.5 U active
cyclin D1-CDK4. Follow module, silent MYC sites, MYC message and the
Multicilin complexes. p107 is free, in a module or repressor, or
phosphorylated. Four ATP per release and four phosphates per return.
Implemented from the equations. No run has exercised this module.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l05_ubtf import active as d1_cdk4
from runs.contributions.l07_smad_rbl1_myc import module, rbl1
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_ccnd2 import active as d2_cdk4
from runs.contributions.l10_ccnd3 import nuclear as d3_cdk4
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l12_mcidas import pair as e2f4_dp1
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


class PocketRelease(Component):
    source = (
        "R-HSA-1226095, PMID 7797074 and 11884610. Pool the three "
        "nuclear cyclin D-CDK4 stocks with equal weight. CDK6 has no "
        "active stock here. Lump the four CDK4 sites into one release "
        "event that spends four ATP. Their order and individual effects "
        "are unresolved. Borrow the 1/(U U T) unit-pool modification that "
        "l05_ubtf uses for the same kinase, with rapid nuclear ATP "
        "exchange. The kinase is read and retained. Only the free module "
        "is a substrate. SMAD-bound and site-held p107 are assumed "
        "protected until they dissociate. Return lumps PP2A B55alpha "
        "(Jayadeva et al. 2010, J Biol Chem 285:29863) at an assumed "
        "0.25/T with no phosphatase stock debited."
    )
    d1: Stock = reads_amount(U)
    d2: Stock = reads_amount(U)
    d3: Stock = reads_amount(U)
    module: Stock = reads_amount(U)
    freed: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    restored: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    removal = parameter(0.25 / T, nonnegative=True)
    release = cycle(rate=activity * (d1 + d2 + d3) * module * atp,
                    per_cycle=[spend(1, module), form(1, freed), form(1, marked),
                               move(4, atp, adp)], publish_extent=True)
    restore = cycle(rate=removal * marked,
                    per_cycle=[move(1, marked, restored), form(4, phosphate)],
                    publish_extent=True)


marked = cell.stock(nucleus, "cdk4_phosphorylated_rbl1", U)
# The module, free p107 and E2F4:DP1 keep their sharing policies in
# l07_smad_rbl1_myc and l07_gmnc.
parts: tuple[Component, ...] = (
    # The lumped 0.25/T return is switched off: the PP2A B55 holoenzyme of
    # l04_phax now owns that dephosphorylation in l06_rbl1_pp2a, so leaving
    # both would remove the same phosphates twice.
    PocketRelease(d1=d1_cdk4, d2=d2_cdk4, d3=d3_cdk4, module=module, freed=e2f4_dp1,
                  marked=marked, restored=rbl1, atp=atp_c, adp=adp_c, removal=0 / T,
                  phosphate=phosphate_c).named("l10_rbl1_cdk4_release"),
    Access(pool=marked).named("l10_rbl1_cdk4_marked_access"),
    degradation(marked, 0.05 / T, source="Retire phosphorylated p107 at the free rate of l07_smad_rbl1_myc."),
)
start: dict[Stock, Quantity] = {marked: 0 * U}
