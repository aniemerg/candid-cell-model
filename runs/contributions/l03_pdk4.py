"""Short forward pulse from cytosolic pyruvate to matrix citrate.

Q16654 rows 450263 and 450265. PMID 11486000, recombinant human E1
single-site substrates: PDK4 acts at sites 1 and 2. Track first inhibitory
phosphorylation only, one ATP per E1 unit removed from active PDC capacity.
UniProt P08559, P10515 and P09622 support sequential PDC turnover, O75390
the citrate synthase balance. Assume buffered water, protons and internal
PDC cofactors. PDC and citrate synthase are stable over the pulse.
All quantities synthetic. Unit substrate pools give fractional turnover
per T comparable to l10_pyruvate. No conversion to cellular concentrations.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, external, flow, form, parameter, reads_amount, spend
from runs.contributions.l03_oxidation import nad, nadh
from runs.contributions.l10_exchange import adp_m, atp_m
from runs.contributions.l10_idh3 import co2
from runs.contributions.l10_pyruvate import pyruvate
from runs.contributions.l10_respiration import gradient
from runs.expression_inventory import matrix, cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import Synthesis, degradation


class PDK4Inhibition(Component):
    source = (
        "Q16654. Assume 0.3/T initial inactivation at 3 U ATP and 1 U kinase. "
        "Measured feedback, PMID 9405293 (Bowker-Kinley 1998, abstract read; "
        "the four mammalian PDK isoenzymes compared under one set of "
        "conditions): NADH alone stimulated PDK1 by 20% and PDK2 by 30%, "
        "NADH plus acetyl-CoA activated those two nearly 200% and 300%, and "
        "PDK4 was activated almost 2-fold by NADH with no further rise on "
        "adding acetyl-CoA. So PDK4 takes gain 1 from NADH and none from "
        "acetyl-CoA; l03_pdk1 overrides both for PDK1. The paper gives "
        "percentages, not midpoints, so 1 U half-saturation is assumed for "
        "each effector. Both are read, not consumed, since the complex "
        "itself turns them over. This closes the loop: acetyl-CoA and NADH "
        "made by PDC now switch the kinase on and so switch PDC off."
    )
    kinase: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    acetyl: Stock = reads_amount(U)
    activity = parameter(0.1 / (U * U * T), nonnegative=True)
    nadh_gain = parameter(1.0, nonnegative=True)
    acetyl_gain = parameter(0.0, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    _reduced = reduced / (half + reduced)
    _acetyl = acetyl / (half + acetyl)
    inhibit = cycle(
        rate=activity * kinase * active * atp
             * (1 + nadh_gain * _reduced + acetyl_gain * _reduced * _acetyl),
        per_cycle=[spend(1, active), spend(1, atp), form(1, inactive), form(1, adp)],
        publish_extent=True,
    )


class PyruvateOxidation(Component):
    source = (
        "O95563 RHEA:64720. Human MPC1:MPC2 heterodimer, "
        "doi:10.1038/s41586-025-08873-8. PMID 29472561 reports 1.1 mM "
        "pyruvate Km for reconstituted MPC2 homo-oligomers. Assume a "
        "separate 1 U midpoint for heterodimer uptake with rapid outer "
        "membrane transit. Spend one proton equivalent and recover the "
        "old 0.5 U/T reference at unit carrier and substrate with 8 U "
        "drive. Only model net uptake, omitting facilitated backflux."
    )
    drive: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    intermediate: Stock = reads_amount(U)
    acyl_arm: Stock = reads_amount(U)
    dithiol: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    acetyl: Stock = reads_amount(U)
    gas: Stock = reads_amount(U)
    entry = parameter(2 / T, nonnegative=True)
    deliver = cycle(
        rate=entry * carrier * outside / (1 * U + outside) * drive / (8 * U + drive),
        per_cycle=[spend(1, outside), spend(1, drive), form(1, substrate)], publish_extent=True,
    )
    # Human-GEM MAR06412. Count a catalytic unit with one limiting
    # DLAT arm as in l05_sirt4, including associated E1 and DLD.
    # PDHX recruits E3 (PMIDs 14638692, 20361979), DLAT transfers
    # the acetyl group. No 1:1 copy ratio inferred from site counts.
    # Allow phosphorylation and delipoylation on resting units only.
    # Retain the former 0.3/T unit input scale for E1 and assume
    # faster arm processing at 1/T each with unit partners.
    activity = parameter(0.3 / (U * T), nonnegative=True)
    transfer = parameter(1 / (U * T), nonnegative=True)
    reset = parameter(1 / (U * T), nonnegative=True)
    # MAR08746, PMID 15313220 human E1. Track the bound two-carbon
    # ThDP intermediate separately from reductive arm acetylation.
    # Assume rapid intracomplex transfer (0.1 T residence). ThDP
    # remains on the unit and no free cofactor is consumed per turn.
    handoff = parameter(10 / T, nonnegative=True)
    decarboxylate = cycle(
        rate=activity * enzyme * substrate,
        per_cycle=[spend(1, substrate), spend(1, enzyme), form(1, intermediate), form(1, gas)],
        publish_extent=True,
    )
    acetylate = flow(source=intermediate, target=acyl_arm,
                     rate=handoff * intermediate, publish_total=True)
    convert = cycle(
        rate=transfer * acyl_arm * free,
        per_cycle=[spend(1, acyl_arm), spend(1, free), form(1, acetyl), form(1, dithiol)],
        publish_extent=True,
    )
    regenerate = cycle(
        rate=reset * dithiol * oxidized,
        per_cycle=[spend(1, dithiol), spend(1, oxidized), form(1, enzyme), form(1, reduced)],
        publish_extent=True,
    )


class CitrateFormation(Component):
    source = "O75390. Hydrolysis releases CoA for another PDC turnover."
    enzyme: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    acetyl: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    activity = parameter(0.5 / (U * U * T), nonnegative=True)
    condense = cycle(
        rate=activity * enzyme * acceptor * acetyl,
        per_cycle=[spend(1, acetyl), spend(1, acceptor), form(1, product), form(1, free)],
        publish_extent=True,
    )


ims_pyruvate = cell.stock(cytosol, "mitochondrial_inter_membrane_pyruvate", U)
mpc = cell.stock(matrix, "active_pyruvate_carrier", U)
substrate = cell.stock(matrix, "pyruvate", U)
pdk4 = cell.stock(matrix, "active_pdk4", U)
pdc = cell.stock(matrix, "active_pdc", U)
phosphorylated = cell.stock(matrix, "phosphorylated_pdc", U)
coa = cell.stock(matrix, "coa", U)
acetyl_coa = cell.stock(matrix, "acetyl_coa", U)
oxaloacetate = cell.stock(matrix, "oxaloacetate", U)
cs = cell.stock(matrix, "active_citrate_synthase", U)
citrate = cell.stock(matrix, "citrate", U)
inhibition = PDK4Inhibition(kinase=pdk4, active=pdc, inactive=phosphorylated, atp=atp_m,
                            adp=adp_m, reduced=nadh, acetyl=acetyl_coa)
intermediate = cell.stock(matrix, "pdc_e1_hydroxyethyl_thdp", U)
acyl_arm = cell.stock(matrix, "pdc_dlat_acetyldihydrolipoyl", U)
dithiol = cell.stock(matrix, "pdc_dlat_dihydrolipoyl", U)
oxidation = PyruvateOxidation(drive=gradient, carrier=mpc, outside=ims_pyruvate, enzyme=pdc, substrate=substrate,
                             intermediate=intermediate, acyl_arm=acyl_arm, dithiol=dithiol,
                             oxidized=nad, reduced=nadh, free=coa, acetyl=acetyl_coa, gas=co2)
condensation = CitrateFormation(enzyme=cs, acceptor=oxaloacetate, acetyl=acetyl_coa,
                                free=coa, product=citrate)


class MuscleKinaseSupply(Synthesis):
    source = (
        "PMC3757184 C2C12 Pdk4 repression by PERM1. Transfer the "
        "direction to a muscle pulse, assuming half delivery at 1 U "
        "effective nuclear PERM1. Pool RNA, translation and import. "
        "Use separately from the hepatic l10_ppara scenario."
    )
    protein: Stock = reads_amount(U)
    regulator: Stock = reads_amount(U)
    rate = parameter(0.05 * U / T, nonnegative=True)
    produce = flow(source=external("implicit_protein_supply"), target=protein,
                   rate=rate * (1 * U) / (1 * U + regulator), publish_total=True)


perm1 = cell.stock(nucleus, "effective_nuclear_perm1", U)
supply = MuscleKinaseSupply(protein=pdk4, regulator=perm1).named("synthesis_" + pdk4.key.replace(".", "_"))
loss = degradation(pdk4, 0.05 / T, source="Borrow illustrative 20 T lifetime from RARS2.")
parts: tuple[Component, ...] = (
    inhibition, oxidation, condensation, supply, loss,
    degradation(mpc, 0.05 / T, source="Borrow SLC25A3 lifetime of 20 T."),
)
# Net CO2 from E1 equals CoA transfers plus the change in E1-bound
# hydroxyethyl and acetylated DLAT units. Both withhold resting PDC.
# Follow newly arrived carbon and newly phosphorylated PDC only.
start: dict[Stock, Quantity] = {
    # Low CoA holds C2 on DLAT before citrate supply. Low NAD+
    # instead holds reduced DLAT after transfer. Count both forms
    # alongside resting, phosphorylated and delipoylated units.
    intermediate: 0 * U, acyl_arm: 0 * U, dithiol: 0 * U, perm1: 0 * U,
    mpc: 1 * U, substrate: 0 * U, pdk4: 1 * U, pdc: 1 * U, phosphorylated: 0 * U,
    coa: 1 * U, acetyl_coa: 0 * U, oxaloacetate: 1 * U, cs: 1 * U, citrate: 0 * U,
}
