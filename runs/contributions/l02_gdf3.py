"""doi:10.1038/s41467-025-59673-7, human recombinant GDF3
binding to ACVR2A-Fc and activin-like reporter responses.
Select a CRIPTO-independent ALK5 cohort as a working assignment.
Use receptor occupancy to couple BMP competition to SMAD2 activation.
No direct BMP sequestration assumed. Fc binding does not calibrate
membrane kinetics. Exclude the alternative ALK7 branch.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_bmp7_acvr2a import BmpSevenRecruitment, SkaPairing, free, atp_c, adp_c
from runs.contributions.l09_spsb1 import resting, active
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class GdfThreeRecruitment(BmpSevenRecruitment):
    source = (
        "Assume paired type II capture before two ALK5 chains, "
        "matching BMP7 1 T unit encounters and 2 T escape. Release "
        "one activated TGFBR1 per ATP to the existing SMAD2 pathway."
    )


ligand, occupied, full = states = tuple(cell.stock(cytosol, name, U) for name in (
    "external_gdf3_dimer", "gdf3_actriia", "gdf3_actriia_alk5",
))
parts: tuple[Component, ...] = (
    SkaPairing(first=free, second=ligand, pair=occupied).named("gdf3_capture"),
    Access(pool=occupied).named("gdf3_actriia_access"),
    Access(pool=full).named("gdf3_alk5_access"),
    GdfThreeRecruitment(occupied=occupied, kinase=resting, full=full, active=active,
                        atp=atp_c, adp=adp_c),
)
# Compare BMP7-induced ALK2 activation at fixed receptor input.
# Count one ActRIIA pair per complex and two resting ALK5 per full.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
