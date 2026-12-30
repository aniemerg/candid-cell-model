"""MAR00284 RHEA:40148. Q86TX2 includes C20 in the human
ACOT1 long-chain range. Select cytosolic saturated C20 from
ER elongation, distinct from arachidonate and from matrix C20.
PMC3162428 supports active FATP2a long-chain ligation. Extrapolate
that route to optional local recapture without membrane transport.

At equal ELOVL3 input compare ELOVL1 C22 production as FATP2a
varies. Each released chain with its CoA can return at a cost of
one ATP to AMP plus PPi. Count one C20, CoA and ACOT1 in the
occupied state, protected from loss. Buffer water and protons.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l05_c20_er import c20
from runs.contributions import l05_fatp2 as ligase
from runs.contributions.l05_stearate import StearoylHydrolysis, active, coa, Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class EicosanoylHydrolysis(StearoylHydrolysis):
    source = "Borrow C18:0 capture 2/(U T), escape and hydrolysis 1/T for C20:0."


class EicosanoateActivation(ligase.MicrosomalLigation):
    source = "Use C16 FATP2a dilute 0.25/(U³ T) coefficient pending C20:0-specific kinetics."


held = cell.stock(cytosol, "acot1_eicosanoyl_coa", U)
acid = cell.stock(cytosol, "eicosanoate", U)
parts: tuple[Component, ...] = (
    EicosanoylHydrolysis(held=held, acid=acid, active=active, stearoyl=c20, coa=coa),
    Access(pool=held).named("acot1_c20_access"),
    Access(pool=c20).named("cytosolic_eicosanoyl_access"),
    EicosanoateActivation(active=ligase.active, acid=acid, coenzyme=coa, ester=c20,
                          atp=ligase.atp_c, amp=ligase.amp, ppi=ligase.ppi),
)
start: dict[Stock, Quantity] = {held: 0 * U, acid: 0 * U}


from runs.contributions.l09_turnover import Access as SharedDemand

# The same finite stock now serves multiple demands.
parts = (*parts,
    SharedDemand(pool=acid).named("bl_l05_eicosanoate_acid_access"),
)
