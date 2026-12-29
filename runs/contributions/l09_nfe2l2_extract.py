"""R-HSA-9758090, PMIDs 28115426 and 33444648. Resolve the
UBXN7-positive branch alongside rapid l09_keap1 release. Use
UFD1-NPLOC4 as the shared p97 cofactor pair. Assume prior motor
association for the resolved cohort and keep it assembled at exit.
Compare VCP access for ER clients and NFE2L2 proteasome arrival.
Loaded retains one motor, one UBXN7, one tagged client and two
KEAP1:NEDD8-CUL3:RBX1 arms. Hepatocyte UBXN7 total cannot set
cytosolic mobile abundance.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_keap1 import ligase, double, tagged, donor
from runs.contributions.l09_spop import CoreExchange
from runs.contributions.l09_turnover import Access
from runs.contributions.l09_ubxn7 import free
from runs.contributions.l09_vcp import motor, atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l12_tgfb1i1 import InhibitorBinding
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class UbxnTransit(CoreExchange):
    source = "Assume free UBXN7 exchanges with the nuclear CUL2 cohort over 1 T each way."


class UbxnMotor(InhibitorBinding):
    source = "Assume one UBXN7 per hexamer, 1/(U T) recruitment and 0.5/T release."


class KeapExtraction(Component):
    source = (
        "Borrow KEAP1 1 T unit-input tag transfer, lumping encounter "
        "with UBXN7 motor. Assume 1 T extraction at unit ATP, one "
        "ATP budget per event as in VCP, water buffered. Retain tag."
    )
    complexed: Stock = reads_amount(U)
    package: Stock = reads_amount(U)
    extractor: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    ligase: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    activity = parameter(1 / (U * T), nonnegative=True)
    tag = cycle(rate=transfer * complexed * package * extractor,
                per_cycle=[move(1, complexed, loaded), spend(1, package), spend(1, extractor)])
    extract = cycle(rate=activity * loaded * atp,
                    per_cycle=[move(1, loaded, product), form(1, ligase), form(1, extractor),
                               move(1, atp, adp), form(1, pi)], publish_extent=True)


mobile, assembled, loaded = states = tuple(cell.stock(cytosol, name, U) for name in (
    "cytosolic_ubxn7", "ubxn7_p97_un", "ubxn7_p97_un_keap1_ub_nfe2l2",
))
parts: tuple[Component, ...] = (
    UbxnTransit(cyt=mobile, nuc=free),
    UbxnMotor(inhibitor=mobile, partner=motor, bound=assembled),
    KeapExtraction(complexed=double, package=donor, extractor=assembled, loaded=loaded,
                   ligase=ligase, product=tagged, atp=atp_c, adp=adp_c, pi=phosphate_c),
    Access(pool=mobile).named("cytosolic_ubxn7_access"),
    Access(pool=assembled).named("ubxn7_vcp_access"),
    Access(pool=double).named("closed_keap1_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
