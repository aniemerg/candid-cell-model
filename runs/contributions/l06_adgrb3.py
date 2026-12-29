"""O60242. Conditional myoblast pulse. Vary available STAB2
at matched BAI3 and compare RAC1-GTP for WAVE capture. Each
occupied contact retains one of each receptor and recruited
additionally holds one competent ELMO-DOCK1 pair. One free GTP
replaces bound GDP per exchange. No second RAC1 reset.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_carmil1 import CorticalRacExchange
from runs.contributions.l02_nrxn2 import TransContact
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_stab2 import free
from runs.contributions.l12_kalrn import inactive, rac, gtp, gdp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class BaiContact(TransContact):
    source = (
        "PMID 30367035 BAI3 and Stabilin-2 interaction in muscle "
        "progenitors. Assume stable signaling contacts exclude STAB2 "
        "uptake during association. Borrow unit-input STAB2 capture "
        "1/(U T) and 2 T residence. Omit C1qL competition."
    )


class BaiRecruitment(TransContact):
    source = (
        "PMID 30367035 ELMO recruitment then stabilization on BAI3. "
        "Start from a membrane-accessible ELMO-DOCK1 cohort with "
        "prior heterotrimeric signaling outside the pulse. Borrow "
        "1/(U T) capture and 0.5/T escape, ordered release."
    )


class DockExchange(CorticalRacExchange):
    source = (
        "Assume DOCK1 acts on the common membrane-accessible RAC1 "
        "only while recruited. Borrow TRIO dilute exchange 1/(U² T)."
    )


receptor, contact, pair, recruited = states = tuple(cell.stock(cytosol, name, U) for name in (
    "surface_adgrb3", "adgrb3_stab2", "available_elmo_dock1", "adgrb3_stab2_elmo_dock1",
))
parts: tuple[Component, ...] = (
    BaiContact(receptor=receptor, sites=free, occupied=contact),
    BaiRecruitment(receptor=contact, sites=pair, occupied=recruited),
    DockExchange(complex_pool=recruited, resting=inactive, active=rac, donor=gtp, released=gdp),
    Access(pool=contact).named("adgrb3_stab2_access"),
    Access(pool=pair).named("elmo_dock1_access"),
    synthesis(pair, 0 * U / T, source="Optional competent pair supply."),
    degradation(pair, 0.1 / T, source="Assume KALRN-like 10 T free lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
