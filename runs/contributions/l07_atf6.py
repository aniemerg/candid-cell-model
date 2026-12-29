"""Reduced ATF6 reaches the XBP1 element via shared COPII and Golgi.

P18850, PMID 11158310 supports sequential S1P and S2P proteolysis.
PMID 11779464 links ATF6 to XBP1 transcription and ERN1 splicing.
PMC86199 supports NF-Y-dependent recognition. Select the permissive
ER exit pulse after reduction by ERP18, leaving basal WFS1 clients
separate. Assume no further BiP retention and rapid nuclear entry.
Use the SREBP two-cut bookkeeping with the first liberated product
representing the luminal fragment here. No SCAP is consumed or returned.
Track the N-terminal equivalent, leaving membrane stub removal implicit.

Compare fixed ATF6 dimer and GSH inputs with limiting versus available
NF-Y, assigning 0.001 U promoter weight in a responsive cell. Count two
N termini per ER dimer and active promoter, one each in transit, Golgi
and nuclear monomer, plus nuclear loss. Both primed and induced sites
hold an NF-Y trimer. Follow XBP1s ribosome use at fixed ERN1 and RTCB.
Without splicing only unspliced RNA is delivered. Its separate translation
is omitted over the pulse.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import accessibility as ac
from runs.contributions import l07_srebp1_release as s, l11_copii as coat, l11_ern1
from runs.contributions import transcription as tx
from runs.contributions.l02_erp18 import monomers
from runs.contributions.l02_nfyc import trimer
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


class Atf6Release(s.SrebpRelease):
    source = "Borrow SREBP 1/(U T) per cleavage, carrier port counts the first released ATF6 fragment."


class XbpOutput(s.MNTTemplate):
    source = "PMID 11779464. Borrow MNT weight per productive site, rapid export and ER localization."


loaded, outbound = (cell.stock(cytosol, "atf6_" + key, U) for key in ("copii", "outbound"))
arrived, membrane, fragment = (s.golgi_stock("atf6_" + key) for key in ("arrival", "site1", "luminal"))
active, site, primed, bound = (
    cell.stock(nucleus, key, U) for key in ("atf6_n", "xbp1_erse", "xbp1_nfy", "xbp1_nfy_atf6_pair")
)
start: dict[Stock, Quantity] = {
    x: 0 * U for x in (loaded, outbound, arrived, membrane, fragment, active, site, primed, bound)
}
parts: tuple[Component, ...] = (
    coat.Budding(cargo=monomers, capacity=coat.free, loaded=loaded,
                 outbound=outbound, arrived=arrived).named("atf6_export"),
    Atf6Release(first=s.s1p, second=s.s2p, arrived=arrived, membrane=membrane,
                active=active, carrier=fragment),
    degradation(active, 0.25 / T, source="Borrow free SREBP 4 T nuclear lifetime."),
    PromoterBinding(free=trimer, vacant=site, bound=primed, opened=ac.opened,
                    closed=ac.closed).named("xbp1_nfy_prime"),
    s.LdlrBinding(factor=active, site=primed, bound=bound).named("xbp1_atf6_capture"),
    XbpOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
              available=bound, message=l11_ern1.precursor),
    *(RemodelerAccess(pool=x).named(f"atf6_access_{i}") for i, x in enumerate((active, primed))),
)
