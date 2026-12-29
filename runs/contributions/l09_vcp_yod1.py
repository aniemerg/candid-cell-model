"""YOD1 docks on a VCP hexamer and adds ER dislocation capacity.

Complex Portal CPX-8128 (ECO:0000353), VCP-YOD1 AAA ATPase complex,
systematic name YOD1:6xVCP, VCP P55072(6). The portal's participant
row names MYOD1 P15172. That contradicts the complex name, the
systematic name and the cited work, so YOD1 Q5VVQ6 is used here.
PMID 19818707 (cultured human cells): the deubiquitinase YOD1
associates with p97 through its UBX-like domain, and a
catalytically inactive YOD1 stalls dislocation of misfolded
proteins from the ER. PMID 36825201 and PMID 28819009 review p97
cofactors. No rate is reported.

The cell had YOD1 only as a free deubiquitinase that rescues tagged
ITCH (l09_yod1) and VCP hexamers that load UFD1:NPL4 (l09_ufd1). Add
the pair. One free YOD1 docks one unloaded hexamer, reversibly. The
pair moves presented ER clients of l09_erad to the extracted pool,
one ATP budget unit per client as in l09_vcp. This is the
YOD1-dependent increment only. HRD1 commitment in l09_erad is
unchanged. UFD1:NPL4, found in the same assemblies in the paper, is
not required here, following the portal's composition. Ubiquitin
trimmed by YOD1 during threading is not counted. The client keeps
its tag for the proteasome.

Which limits: by default YOD1, an optional input that is zero. With
YOD1 supplied, the unloaded hexamer limits. UFD1:NPL4 loading, SVIP,
UBXD1 remodeling and the HSF1 sensor all draw on that hexamer, so
each gets fewer as YOD1 holds some. Docked YOD1 is
also closed to ITCH rescue, so more tagged ITCH reaches the
proteasome. Downstream, extracted ERAD clients and their proteasome
slots rise and cytosolic ATP is used. Silent without YOD1.

Compare extracted ERAD clients, VCP:UFD1:NPL4 motors and rescued
ITCH at equal presented clients across YOD1. Count one hexamer and
one YOD1 in the docked stock. Implemented without execution.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l09_erad import extracted, presented
from runs.contributions.l09_plaa import PLAARecruitment
from runs.contributions.l09_vcp import hexamer
from runs.contributions.l09_yod1 import enzyme as yod1
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Yod1Docking(PLAARecruitment):
    source = (
        "CPX-8128, PMID 19818707. Assumed, the l09_plaa values: "
        "1/(U T) recruitment and 1 T mean retention. One YOD1 per "
        "hexamer, the other N domains left unresolved. Docking "
        "alone spends no ATP."
    )


class AssistedDislocation(Component):
    source = (
        "PMID 19818707. Borrow the low-load law and 1/(U U T) value "
        "of l09_vcp: linear in docked pair, presented client and "
        "ATP, one ATP budget unit per client with repeated "
        "hydrolysis pooled. The pair is retained."
    )
    pair: Stock = reads_amount(U)
    presented: Stock = reads_amount(U)
    extracted: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    dislocate = cycle(rate=activity * pair * presented * atp,
                      per_cycle=[spend(1, presented), spend(1, atp), form(1, extracted), form(1, adp)],
                      publish_extent=True)


held = cell.stock(cytosol, "vcp_yod1", U)
parts: tuple[Component, ...] = (
    Yod1Docking(motor=hexamer, site=yod1, retained=held).named("l09_vcp_yod1_docking"),
    AssistedDislocation(pair=held, presented=presented, extracted=extracted,
                        atp=atp_c, adp=adp_c).named("l09_vcp_yod1_dislocation"),
)
# The unloaded hexamer keeps the policy in l09_hsf1, presented ERAD clients
# the one in l09_ube2g2 and free YOD1 the one in l09_yod1.
start: dict[Stock, Quantity] = {held: 0 * U}
