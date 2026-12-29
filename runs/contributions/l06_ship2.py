"""Human-GEM 2.2.0 MAR06557 (CC BY 4.0). Select INPPL1.
Compare CLASP2 docking, ARAP1 lipid access and INPP4A input
at fixed membrane LL5beta over filamin availability. Count one
LL5beta and one filamin contact in both occupied states. Only
the second holds SHIP2. Each lipid conversion releases one Pi.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_migfilin import filamin
from runs.contributions.l01_obsl1 import client
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_inpp5j import PippConversion, pip3, pair, phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class CorticalPairing(SkaPairing):
    source = (
        "PMID 20236936 LL5beta recruits FLNA and SHIP2 at PIP3 "
        "sites. Start after LL5beta localization. Assume sequential "
        "recruitment, exclusion of CLASP2 and reverse-order escape "
        "with 1 T encounter at unit stock and 2 T residence as for "
        "CLASP2 docking. Interpret shared filamin as FLNA here."
    )


class LocalShip2(PippConversion):
    source = (
        "MAR06557. Only the ternary fraction acts in this surface "
        "patch. Borrow PIPP midpoint 1 U and turnover 1/T. Buffer "
        "water and protons. No action assigned to cytosolic enzyme."
    )


mobile = cell.stock(cytosol, "mobile_inppl1", U)
platform = cell.stock(cytosol, "phldb2_flna", U)
active = cell.stock(cytosol, "phldb2_flna_ship2", U)
parts: tuple[Component, ...] = (
    CorticalPairing(first=client, second=filamin, pair=platform).named("ll5_filamin"),
    CorticalPairing(first=platform, second=mobile, pair=active).named("ship2_recruitment"),
    LocalShip2(active=active, tri=pip3, bis=pair, pi=phosphate_c),
    Access(pool=mobile).named("free_ship2_access"),
    Access(pool=platform).named("ll5_flna_access"),
    synthesis(mobile, 0 * U / T, source="Optional recruitment-competent SHIP2 cohort."),
    degradation(mobile, 0.1 / T, source="Borrow PIPP lifetime of 10 T for free protein."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (mobile, platform, active)}
