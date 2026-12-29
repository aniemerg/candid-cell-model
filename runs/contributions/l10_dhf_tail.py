"""At matched TYMS supply compare the FPGS pulse against immediate
DHFR return to SHMT1. Keep each incomplete tail if ATP runs out.
Count one folate per molecule, n-1 added glutamates per Glu-n tail
and one ATP to ADP plus Pi per addition. Reduced pentaglutamate joins the THF route but stays
distinct from monoglutamate THF. MAR05392 calls the product hexaglutamate.
Since THF already includes one glutamate, count five additions from THF,
the first in l06_fpgs. Six additions would give a heptaglutamate.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_mthfr import dhf
from runs.contributions.l05_dhfr import FolateRecovery, active as reductase
from runs.contributions.l05_shmt1 import shmt1, glycine
from runs.contributions.l05_shmt1 import gar, gart
from runs.contributions.l06_mthfs import GarFormylation, donor, fgar
from runs.contributions.l06_asct1 import serine
from runs.contributions.l05_txnrd1 import nadph, nadp
from runs.contributions.l06_fpgs import active, extended
from runs.contributions.l08_vglut1 import glutamate
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class FourExtensions(Component):
    source = (
        "MAR08105, MAR05392 and MAR07908. Purified human cytosolic FPGS accepts DHF PMID "
        "8662720. Assume distributive additions with equally weighted "
        "tails competing for one pool. Borrow l06_fpgs 1 U midpoints "
        "and 1/T ceiling in the low-THF limit. Buffer protons."
    )
    enzyme: Stock = reads_amount(U)
    one: Stock = reads_amount(U)
    two: Stock = reads_amount(U)
    three: Stock = reads_amount(U)
    four: Stock = reads_amount(U)
    five: Stock = reads_amount(U)
    other_a: Stock = reads_amount(U)
    other_b: Stock = reads_amount(U)
    other_c: Stock = reads_amount(U)
    other_d: Stock = reads_amount(U)
    third_a: Stock = reads_amount(U)
    third_b: Stock = reads_amount(U)
    third_c: Stock = reads_amount(U)
    third_d: Stock = reads_amount(U)
    extra: Stock = reads_amount(U)
    formyl_six: Stock = reads_amount(U)
    dhf_five: Stock = reads_amount(U)
    dhf_six: Stock = reads_amount(U)
    glu: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    _other = other_a + other_b + other_c + other_d + third_a + third_b + third_c + third_d
    _long = extra + formyl_six + dhf_five + dhf_six
    _rate = (turnover * enzyme / (1 * U + one + two + three + four + _other + _long)
             * glu / (1 * U + glu) * atp / (1 * U + atp))
    add_2 = cycle(rate=_rate * one, per_cycle=[
        move(1, one, two), spend(1, glu), move(1, atp, adp), form(1, pi),
    ], publish_extent=True)
    add_3 = cycle(rate=_rate * two, per_cycle=[
        move(1, two, three), spend(1, glu), move(1, atp, adp), form(1, pi),
    ], publish_extent=True)
    add_4 = cycle(rate=_rate * three, per_cycle=[
        move(1, three, four), spend(1, glu), move(1, atp, adp), form(1, pi),
    ], publish_extent=True)
    add_5 = cycle(rate=_rate * four, per_cycle=[
        move(1, four, five), spend(1, glu), move(1, atp, adp), form(1, pi),
    ], publish_extent=True)


class DhfExtensions(FourExtensions):
    source = (
        "MAR08106. Retain the same assumed 1 U FPGS midpoint at DHF-Glu5. "
        "Compare direct Glu5 reduction with Glu6 production supplying "
        "SHMT1 after reduction. The latter branch spends one extra ATP."
    )
    seven: Stock = reads_amount(U)
    add_6 = cycle(rate=FourExtensions._rate * FourExtensions.dhf_five, per_cycle=[
        move(1, FourExtensions.dhf_five, FourExtensions.dhf_six), spend(1, FourExtensions.glu),
        move(1, FourExtensions.atp, FourExtensions.adp), form(1, FourExtensions.pi),
    ], publish_extent=True)
    # MAR08107. Same assumed affinity at Glu6. Compare retention of
    # the additional glutamate in THF-Glu7 versus Glu6 delivery to SHMT1.
    add_7 = cycle(rate=FourExtensions._rate * FourExtensions.dhf_six, per_cycle=[
        move(1, FourExtensions.dhf_six, seven), spend(1, FourExtensions.glu),
        move(1, FourExtensions.atp, FourExtensions.adp), form(1, FourExtensions.pi),
    ], publish_extent=True)


class LongTailReduction(FolateRecovery):
    source = (
        "Borrow P00374 dilute 1/(U² T) coefficient from l05_dhfr for "
        "DHF-Glu5 through Glu7, assuming no length discrimination at low occupancy. "
        "Reduce the core only. Intermediate reductions omitted."
    )


tails = tuple(cell.stock(cytosol, f"dhf_glu{n}", U) for n in range(2, 8))
thf5 = cell.stock(cytosol, "thf_glu5", U)
thf3, thf4, thf6, methylene6 = (
    cell.stock(cytosol, name, U) for name in ("thf_glu3", "thf_glu4", "thf_glu6", "methylene_thf_glu6")
)


class LongTailOneCarbon(Component):
    source = (
        "P34896 SHMT1. Assume THF-Glu6 access and dilute rates as for "
        "l05_shmt1. Chain-dependent folate binding PMID 2445177 does "
        "not establish human Glu6 turnover. Compare glycine supply to "
        "GART across FPGS pulses, retaining all six glutamates."
    )
    enzyme: Stock = reads_amount(U)
    empty: Stock = reads_amount(U)
    charged: Stock = reads_amount(U)
    ser: Stock = reads_amount(U)
    gly: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    load = cycle(rate=activity * enzyme * empty * ser,
                 per_cycle=[move(1, empty, charged), move(1, ser, gly)], publish_extent=True)
    unload = cycle(rate=activity * enzyme * charged * gly,
                   per_cycle=[move(1, charged, empty), move(1, gly, ser)], publish_extent=True)


class PentaglutamateDonation(GarFormylation):
    source = (
        "MAR07908. Assume GART can use ten-formyl-THF-Glu5 at "
        "the dilute 1/(U² T) scale of l06_mthfs. Transfer only "
        "the one-carbon unit to GAR. Return intact THF-Glu5 for "
        "hexaglutamate production, preserving all four added residues."
    )


class FormylExtensions(FourExtensions):
    source = (
        "MAR07910. Apply the same 1 U midpoint to the fifth acceptor "
        "in the common site denominator. Spend one further glutamate "
        "and ATP if GART has not yet removed the formyl carbon."
    )
    seven: Stock = reads_amount(U)
    add_6 = cycle(rate=FourExtensions._rate * FourExtensions.five, per_cycle=[
        move(1, FourExtensions.five, FourExtensions.formyl_six), spend(1, FourExtensions.glu),
        move(1, FourExtensions.atp, FourExtensions.adp), form(1, FourExtensions.pi),
    ], publish_extent=True)
    # MAR07912. Assume equal binding and turnover at Glu6. Compare
    # immediate GART transfer with delayed delivery via Glu7 while
    # counting the extra ATP and one extra retained glutamate.
    add_7 = cycle(rate=FourExtensions._rate * FourExtensions.formyl_six, per_cycle=[
        move(1, FourExtensions.formyl_six, seven), spend(1, FourExtensions.glu),
        move(1, FourExtensions.atp, FourExtensions.adp), form(1, FourExtensions.pi),
    ], publish_extent=True)


class HexaglutamateDonation(GarFormylation):
    source = (
        "Assume unchanged dilute GART activity 1/(U² T) for Glu6, "
        "returning THF-Glu6 to the reversible SHMT1 route."
    )


thf7 = cell.stock(cytosol, "thf_glu7", U)
formyl = tuple(cell.stock(cytosol, f"ten_formyl_thf_glu{n}", U) for n in range(2, 8))
formyl_extension = FormylExtensions(
    extra=formyl[3], formyl_six=formyl[4], seven=formyl[5], dhf_five=tails[3], dhf_six=tails[4],
    enzyme=active, one=donor, two=formyl[0], three=formyl[1], four=formyl[2], five=formyl[3],
    other_a=extended, other_b=thf3, other_c=thf4, other_d=thf5,
    third_a=dhf, third_b=tails[0], third_c=tails[1], third_d=tails[2],
    glu=glutamate, atp=atp_c, adp=adp_c, pi=phosphate_c,
).named("ten_formyl_extensions")
extension = DhfExtensions(
    extra=formyl[3], formyl_six=formyl[4], dhf_five=tails[3], dhf_six=tails[4], seven=tails[5],
    enzyme=active, one=dhf, two=tails[0], three=tails[1], four=tails[2], five=tails[3],
    third_a=donor, third_b=formyl[0], third_c=formyl[1], third_d=formyl[2],
    other_a=extended, other_b=thf3, other_c=thf4, other_d=thf5,
    glu=glutamate, atp=atp_c, adp=adp_c, pi=phosphate_c,
).named("dhf_extensions")
elongate = FourExtensions(
    extra=formyl[3], formyl_six=formyl[4], dhf_five=tails[3], dhf_six=tails[4],
    enzyme=active, one=extended, two=thf3, three=thf4, four=thf5, five=thf6,
    third_a=donor, third_b=formyl[0], third_c=formyl[1], third_d=formyl[2],
    other_a=dhf, other_b=tails[0], other_c=tails[1], other_d=tails[2],
    glu=glutamate, atp=atp_c, adp=adp_c, pi=phosphate_c,
).named("thf_extensions")
recovery = LongTailReduction(enzyme=reductase, substrate=tails[3], product=thf5, reduced=nadph, oxidized=nadp)
exchange = LongTailOneCarbon(enzyme=shmt1, empty=thf6, charged=methylene6, ser=serine, gly=glycine)
parts: tuple[Component, ...] = (
    extension, recovery, elongate, exchange, Access(pool=dhf).named("cytosolic_dhf_access"),
    Access(pool=tails[3]).named("dhf_pentaglutamate_access"),
    Access(pool=tails[4]).named("dhf_hexaglutamate_access"),
    LongTailReduction(enzyme=reductase, substrate=tails[5], product=thf7,
                      reduced=nadph, oxidized=nadp).named("dhfr_glu7"),
    LongTailReduction(enzyme=reductase, substrate=tails[4], product=thf6,
                      reduced=nadph, oxidized=nadp).named("dhfr_glu6"),
    formyl_extension, Access(pool=gar).named("glycinamide_ribonucleotide_access"),
    PentaglutamateDonation(enzyme=gart, gar=gar, donor=formyl[3], thf=thf5, product=fgar),
    Access(pool=formyl[3]).named("formyl_pentaglutamate_access"),
    HexaglutamateDonation(enzyme=gart, gar=gar, donor=formyl[4], thf=thf6, product=fgar),
    Access(pool=formyl[4]).named("formyl_hexaglutamate_access"),
    # The SHMT1 reverse step above and the MTHFD1 dehydrogenase of
    # l10b_mthfd1_glu6 both draw this pool, so it needs a split here,
    # in its owner's file. THF-Glu6 is drawn by SHMT1 loading, the sixth
    # FPGS addition and the MTHFD1 formate ligation of the same module.
    Access(pool=methylene6).named("methylene_hexaglutamate_access"),
    Access(pool=thf6).named("thf_hexaglutamate_access"),
    # Extend the same dilute 1/(U² T) GART approximation to Glu7.
    GarFormylation(enzyme=gart, gar=gar, donor=formyl[5], thf=thf7, product=fgar).named("gart_glu7"),
)
start: dict[Stock, Quantity] = {pool: 0 * U for pool in (*tails, *formyl, thf3, thf4, thf5, thf6, thf7, methylene6)}
