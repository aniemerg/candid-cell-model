"""PMID 26644512, Xenopus multiciliated epidermis and interaction
assays. Transfer NPHP4-dependent basal recruitment of Inturned
and DAAM1 to a human multiciliated epithelial pulse. Assume local
activation permissive after recruitment, without claiming direct
relief of autoinhibition by Inturned. Supply basal-body NPHP4 in
place of adhesion input and accessible INTU outside preformed CPLANE.

Compare filament-dependent CPLANE positioning and FZD4 recruitment
at fixed DAAM1 with variable basal NPHP4. All three complexes hold
one NPHP4 and INTU. Open and loaded each add one DAAM1 dimer,
loaded also one PFN2:ACTB. Growth returns PFN2 and deposits ACTB.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l01_daam1 as d
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class BasalContact(d.DaamRecruitment):
    source = (
        "One available contact per partner. Transfer DAAM1 "
        "1/(U T) encounter and 2 T residence to basal assembly "
        "and profiling of the PFN2:ACTB encounter."
    )


class SubapicalGrowth(d.DaamGrowth):
    source = (
        "Assume local barbed ends and basal formin activation "
        "permissive. Borrow 1 T DAAM1 handoff with no direct "
        "FZD4 or DVL3 reservation for this cohort."
    )


site, adaptor, pair, opened, loaded = states = tuple(cell.stock(cytosol, name, U) for name in (
    "basal_body_nphp4", "mobile_intu", "basal_nphp4_intu",
    "nphp4_intu_daam1", "nphp4_intu_daam1_pfn2_actb",
))
parts: tuple[Component, ...] = (
    BasalContact(first=site, second=adaptor, pair=pair).named("basal_intu_recruitment"),
    BasalContact(first=pair, second=d.dimer, pair=opened).named("intu_daam1_contact"),
    BasalContact(first=opened, second=d.cargo, pair=loaded).named("intu_daam1_profilactin"),
    SubapicalGrowth(loaded=loaded, opened=opened, profilin=d.free, polymer=d.filament),
    Access(pool=pair).named("basal_intu_access"),
    Access(pool=opened).named("intu_daam1_access"),
    Access(pool=loaded).named("loaded_intu_daam1_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
