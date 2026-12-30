"""Compare finite dCMP pulses with matched dCTP and methylene-THF.

Count dCMP + dUMP + dTMP + dTDP + dTTP for pyrimidine balance.
Each deamination releases one ammonium. Two phosphorylations consume
two shared ATP per dTTP, with dTDP retaining the first phosphate.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l01_mthfr import dump, dtmp
from runs.contributions.l02_glycan import kinase
from runs.contributions.l08_slc12a9 import released
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class CytidylateEditing(Component):
    source = (
        "P32321 row 240683 and NCBI Gene 1635, human DCTD homohexamer "
        "activated by dCTP and inhibited by dTTP. Assume competing effector "
        "occupancy with unit half-response and negligible unactivated "
        "flux. At 1 U dCTP and enzyme, 1/T before feedback, comparable "
        "to TYMS at unit inputs. Water implicit."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    activator: Stock = reads_amount(U)
    inhibitor: Stock = reads_amount(U)
    ammonium: Stock = reads_amount(U)
    activity = parameter(2 / (U * T), nonnegative=True)
    convert = cycle(
        rate=activity * enzyme * substrate * activator / (1 * U + activator + inhibitor),
        per_cycle=[spend(1, substrate), form(1, product), form(1, ammonium)], publish_extent=True,
    )


class ThymidineKinaseStep(Component):
    source = (
        "DTYMK EC 2.7.4.9 and shared NDPK EC 2.7.4.6. Assume forward "
        "phosphate transfer in the pulse and borrow 1/(U² T) from "
        "l02_glycan for both steps. Implicit magnesium, no DNA synthesis."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    transfer = cycle(
        rate=activity * enzyme * substrate * atp,
        per_cycle=[spend(1, substrate), spend(1, atp), form(1, product), form(1, adp)],
        publish_extent=True,
    )


class ThymidylateKinase(Component):
    source = (
        "R-HSA-73635, P23919. Lee and Cheng 1977 J Biol Chem 252:5686 "
        "(PMID 18469), enzyme purified from human leukemic blasts: "
        "sequential mechanism, dTMP the only preferred acceptor, and "
        "dTTP competing with both substrates with measured Ki 0.75 mM. "
        "Keep the dilute 1/(U² T) transfer of ThymidineKinaseStep, so "
        "nothing changes without dTTP. Add the end-product term for "
        "dilute substrates. Borrow 100 micromolar per U from "
        "l11_nt5c3a and l10_prps2, giving 7.5 U. The measured Km of "
        "0.25 mM MgATP and 40 micromolar dTMP are not applied. "
        "Saturation would change the unit-input rate other routes "
        "were matched to. l10_dtymk_return carries the same term."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    inhibitor: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    half_inhibition = parameter(7.5 * U, within=(0.001, 1000))
    # Conditional kinetic update. These terms supersede the dilute or
    # illustrative midpoint assumptions for the named substrates only.
    # DTYMK P23919, human apparent Km 5 uM for dTMP, PMID 12614151.
    # Assume 10 micromolar per U for dtmp. Retain the original low-substrate slope.
    apparent_dtymk_substrate = parameter(0.5 * U, within=(1e-8, 100000))
    transfer = cycle(
        rate=(activity * enzyme * substrate * atp / (1 + inhibitor / half_inhibition))
                 * apparent_dtymk_substrate / (apparent_dtymk_substrate + substrate),
        per_cycle=[spend(1, substrate), spend(1, atp), form(1, product), form(1, adp)],
        publish_extent=True,
    )


dctd = cell.stock(cytosol, "active_dctd_hexamer", U)
dtymk = cell.stock(cytosol, "active_dtymk", U)
dcmp = cell.stock(cytosol, "dcmp", U)
dctp = cell.stock(cytosol, "dctp", U)
dtdp = cell.stock(cytosol, "dtdp", U)
dttp = cell.stock(cytosol, "dttp", U)
deamination = CytidylateEditing(enzyme=dctd, substrate=dcmp, product=dump,
                                activator=dctp, inhibitor=dttp, ammonium=released)
first = ThymidylateKinase(enzyme=dtymk, substrate=dtmp, product=dtdp, atp=atp_c, adp=adp_c,
                          inhibitor=dttp).named("dtymk")
second = ThymidineKinaseStep(enzyme=kinase, substrate=dtdp, product=dttp, atp=atp_c, adp=adp_c).named("ndpk_dtdp")
parts: tuple[Component, ...] = (
    deamination, first, second,
    *(rule for catalyst in (dctd, dtymk) for rule in (
        synthesis(catalyst, 0.05 * U / T, source="Assume active supply balancing 1 U."),
        degradation(catalyst, 0.05 / T, source="Assume slow retirement over 20 T."),
    )),
)
start: dict[Stock, Quantity] = {dctd: 1 * U, dtymk: 1 * U, dcmp: 0 * U, dctp: 1 * U, dtdp: 0 * U, dttp: 0 * U}
