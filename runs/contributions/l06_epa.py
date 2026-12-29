"""At equal EPA-CoA supply compare ELOVL2 delivery and AMP
formation. A completed hydrolysis and reactivation returns C20:5
and CoA to the starting forms, converting ATP to AMP and PPi.
No exchange with matrix EPA or background free acid delivery.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l06_acsl4 as ligase
from runs.contributions.l06_acot1 import active, OleoylHydrolysis
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_elovl2 import epa
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.contributions.l05_acsl4_epa import acid


class EpaRelease(OleoylHydrolysis):
    source = (
        "MAR00362 RHEA:67713. Choose cytosolic ACOT1 and assume "
        "the same 1 U and 1/T scales as C18:1 with dilute combined "
        "acyl occupancy. Buffer water and proton."
    )


class EpaActivation(ligase.ArachidonateActivation):
    source = (
        "DOI 10.1248/bpb.b19-00085 recombinant human ACSL4 variants "
        "accept EPA. Borrow arachidonate 1/(U³ T) dilute coefficient "
        "without extrapolating relative activity to human tissues."
    )


parts: tuple[Component, ...] = (
    EpaRelease(enzyme=active, ester=epa, acid=acid, free=ligase.coa),
    EpaActivation(enzyme=ligase.active, acid=acid, free=ligase.coa, acyl=epa,
                  atp=ligase.atp_c, amp=ligase.amp, ppi=ligase.ppi).named("epa_epaactivation"),
    Access(pool=epa).named("cytosolic_epa_coa_access"),
)
start: dict[Stock, Quantity] = {}
