"""MAR04782. PMID 10486279, recombinant human CROT transfers
4,8-dimethylnonanoyl groups. PMID 9469587 links peroxisomal C11
to mitochondrial C9 in fibroblasts. Retain the conditional 4R
cohort of l03_c11_carnitine throughout. No stereoisomer fractions
inferred. SLC25A20 remains mitochondrial, with effective paired
peroxisomal passage as for C2.

doi:10.1152/physrev.00051.2021 describes three peroxisomal turns.
Start after the first. For C16 with no alpha methyl group, assume
ACOX1 and ACAA1 as for saturated straight chains. Select a distal
configuration yielding 2R,6R,10-trimethylundecanoyl-CoA. Resolve
AMACR before 2S oxidation by ACOX2, then SCPx. Borrow corresponding
dilute rates from C26 and pristanoyl-CoA modules. Compare matrix
C9 production at fixed C16 with varying CROT. Per completed pair
16 = 2 + 3 + 11, two NADH and two peroxide. CROT frees one CoA.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l06_scpx as px
from runs.contributions.l03_c11_carnitine import outer, carnitine
from runs.contributions.l06_c26 import turn
from runs.contributions.l06_thca_entry import SterolOxidation, amacr, acox2, oxygen, peroxide
from runs.contributions.l08_perox_crat import EsterReturn, local
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_crot import PeroxisomalCarnitineTransfer, active
from runs.nuclear_inventory import cell


class BranchedTransfer(PeroxisomalCarnitineTransfer):
    source = (
        "PMID 10486279. Use the C8 substrate port for the branched "
        "C11 ester and assume its 1/(U² T) dilute transfer coefficient."
    )


r, s, enoyl, hydroxy, keto, donor, ester = (
    cell.stock(px.peroxisome, label, U) for label in (
        "trimethylundecanoyl_2r_coa", "trimethylundecanoyl_2s_coa",
        "trimethylundecenoyl_coa", "hydroxytrimethylundecanoyl_coa",
        "oxotrimethylundecanoyl_coa", "4r_8_dimethylnonanoyl_coa",
        "4r_8_dimethylnonanoylcarnitine",
    )
)
middle, intermediates = turn("16_pristanate", px.shorter, r)
parts: tuple[Component, ...] = (
    *middle,
    SterolOxidation(racemase=amacr, oxidase=acox2, r=r, s=s, product=enoyl,
                    gas=oxygen, oxidant=peroxide).named("trimethylundecanoyl_oxidation"),
    Access(pool=s).named("trimethylundecanoyl_2s_access"),
    px.BranchedShortening(whole=px.dbp.active, hyd=px.hyd, dh=px.dh, intact=px.full,
                          cut=px.cut, unsaturated=enoyl, hydroxy=hydroxy, keto=keto,
                          nad=px.dbp.nad, nadh=px.dbp.nadh, coa=px.coa,
                          shorter=donor, propionyl=px.propionyl).named("branched_c14_turn"),
    BranchedTransfer(enzyme=active, octanoyl=donor, carnitine=local, ester=ester, coa=px.coa).named("pristanate_c11_branchedtransfer"),
    EsterReturn(inside=ester, outside=outer, free_in=local,
                free_out=carnitine).named("peroxisomal_c11_exchange"),
    Access(pool=outer).named("cytosolic_branched_c11_ester_access"),
)
start: dict[Stock, Quantity] = {
    stock: 0 * U for stock in (r, s, enoyl, hydroxy, keto, donor, ester, *intermediates)
}
