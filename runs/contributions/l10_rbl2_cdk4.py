"""Quiescent-cell p130 holds E2F4:DP1 until cyclin D-CDK4 phosphorylates it.

Reactome R-HSA-1226094, nucleoplasm. PMID 11157749, U2OS cells:
p130 carries 22 phosphorylation sites in vivo, three of them specific
to CDK4(6), and a mutant lacking those three imposes a more sustained
G1 block through phosphorylation-regulated E2F binding. CDK4 is the
catalytic subunit of the D cyclin pairs. PMID 9144196 shows that
E2F-4 depends on a pocket protein to stay nuclear.

p130 (RBL2) had no stock. Add an optional nuclear cohort for a
quiescent or early G1 cell, absent by default so existing E2F4:DP1
comparisons are unchanged. It pairs with the shared E2F4:DP1 pool
on the same terms as p107 in l07_smad_rbl1_myc.

Depleted pool. The p130:E2F4:DP1 module. Released material. E2F4:DP1
returns to the shared pair pool, where p107, Multicilin and GMNC
can take it. So supplying p130 lowers the p107 module and the SMAD
repressor on MYC, and CDK4 activity gives the pair back. Loss of
nuclear retention of free E2F-4 is not modeled. Phosphorylated p130
cannot rebind until its phosphates are removed.

Supply 0.5 U p130 with E2F4:DP1, then compare 0 and 0.5 U active
cyclin D-CDK4. Follow both pocket modules and silent MYC sites. p130
is free, in a module or phosphorylated. Three ATP per release and
three phosphates per return. Implemented from the equations. No run
has exercised this module.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l05_ubtf import active as d1_cdk4
from runs.contributions.l07_smad_rbl1_myc import RepressorContact
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_ccnd2 import active as d2_cdk4
from runs.contributions.l10_ccnd3 import nuclear as d3_cdk4
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l12_mcidas import pair as e2f4_dp1
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class QuiescentPocketContact(RepressorContact):
    source = (
        "PMID 11157749 for phosphorylation-regulated p130 binding of E2F. "
        "One p130 per E2F4:DP1. Borrow the p107 contact of "
        "l07_smad_rbl1_myc, 1/(U T) encounter and 2 T residence, so the "
        "two pocket proteins compete on equal terms. E2F5 has no stock."
    )


class P130Release(Component):
    source = (
        "R-HSA-1226094, PMID 11157749. Same form as l10_rbl1_cdk4. Pool "
        "the three nuclear cyclin D-CDK4 stocks with equal weight and "
        "lump the three CDK4-specific sites into one release that spends "
        "three ATP. Borrow 1/(U U T) from l05_ubtf. The kinase is read "
        "and retained. Return lumps an unidentified phosphatase at an "
        "assumed 0.25/T. The other 19 sites and later SKP2-dependent "
        "disposal are not modeled."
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
                               move(3, atp, adp)], publish_extent=True)
    restore = cycle(rate=removal * marked,
                    per_cycle=[move(1, marked, restored), form(3, phosphate)],
                    publish_extent=True)


rbl2, module, marked = states = tuple(cell.stock(nucleus, key, U) for key in (
    "available_rbl2", "rbl2_e2f4_dp1", "cdk4_phosphorylated_rbl2",
))
parts: tuple[Component, ...] = (
    synthesis(rbl2, 0 * U / T, source="Optional quiescent or early G1 cohort. Absorbs translation and import."),
    degradation(rbl2, 0.05 / T, source="Assume the 20 T free nuclear lifetime used for p107."),
    QuiescentPocketContact(first=e2f4_dp1, second=rbl2,
                           pair=module).named("l10_rbl2_e2f4_dp1_contact"),
    # The lumped 0.25/T return is switched off: the PP2A B55 holoenzyme of
    # l04_phax now owns that dephosphorylation in l06_rbl2_pp2a, so leaving
    # both would remove the same phosphates twice.
    P130Release(d1=d1_cdk4, d2=d2_cdk4, d3=d3_cdk4, module=module, freed=e2f4_dp1,
                marked=marked, restored=rbl2, atp=atp_c, adp=adp_c, removal=0 / T,
                phosphate=phosphate_c).named("l10_rbl2_cdk4_release"),
    degradation(marked, 0.05 / T, source="Retire phosphorylated p130 at the free rate."),
    *(Access(pool=s).named(f"l10_{key}_access") for s, key in (
        (rbl2, "rbl2_free"), (module, "rbl2_module"), (marked, "rbl2_marked"),
    )),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
