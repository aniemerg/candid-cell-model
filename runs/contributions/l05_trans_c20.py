"""MAR11749. Intercept the 2E,11Z,14Z intermediate on the ER
cytosolic face between HACD2 and TECR. Compare FADS2 delta-8
input and ATP expenditure as ACOT1 varies. Count one C20 chain
through free acid, thioester and occupied ACOT1. Each completed
salvage loop returns one CoA to ester at cost of ATP to AMP plus
PPi. No double bond changes in hydrolysis or reactivation.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l05_c20diene import trans
from runs.contributions.l05_eicosanoate import (
    EicosanoateActivation, EicosanoylHydrolysis, Access, active, coa, ligase,
)
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class EnoylCapture(EicosanoylHydrolysis):
    source = (
        "Q86TX2 long-chain range and Human-GEM candidate. Assume "
        "one tenth of l05_eicosanoate capture for limited access "
        "during elongation, same 1/T release and hydrolysis. "
        "Buffer proton and water. No measured isomer selectivity."
    )


class EnoylReturn(EicosanoateActivation):
    source = (
        "FATP2a long-chain ligation PMC3162428. Trans substrate "
        "acceptance uncertain. Optional local recapture at suggested "
        "C20:0 proxy 0.25/(U³ T) only in a sensitivity comparison."
    )


held = cell.stock(cytosol, "acot1_trans_2_cis_11_14_c20_coa", U)
acid = cell.stock(cytosol, "trans_2_cis_11_14_eicosatrienoate", U)
parts: tuple[Component, ...] = (
    EnoylCapture(held=held, acid=acid, active=active, stearoyl=trans, coa=coa, capture=0.2 / (U * T)),
    Access(pool=held).named("acot1_trans2_c20_n6_access"),
    Access(pool=trans).named("er_trans2_c20_n6_access"),
    EnoylReturn(active=ligase.active, acid=acid, coenzyme=coa, ester=trans,
                atp=ligase.atp_c, amp=ligase.amp, ppi=ligase.ppi, activity=0 / (U * U * U * T)),
)
start: dict[Stock, Quantity] = {held: 0 * U, acid: 0 * U}
