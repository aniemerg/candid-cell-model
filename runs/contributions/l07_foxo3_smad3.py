"""Nuclear FOXO3 joins the SMAD3:SMAD4 trimer to open a CDKN1A route.

R-HSA-9617996, with R-HSA-9618004 and R-HSA-9617838 for the
promoter. PMID 15084259 (neuroepithelial and glioblastoma cells,
TGF-beta) found FoxO proteins bound by activated Smads, the joint
complex switching on p21Cip1, and PI3K opposing it through FoxO
nuclear exclusion. Reactome places the contact on SMAD3 or SMAD4
and excludes some SMAD2 isoforms, so select the existing 2:1
SMAD3:SMAD4 trimer and not the SMAD2 pair. Select FOXO3, the
available nuclear stock whose YWHAZ export already stands for the
PI3K input. FOXO1 has no stock and FOXO4 has only a JNK-marked
nuclear form, so both are left out as unknown, not zero. FOXG1
blocking is not included.

Assume one FOXO3 per trimer, a 1 T encounter at unit partners and
2 T residence, with no measured affinity. The complex takes the
shared conditional CDKN1A slot in competition with TAp63 and p53
as an allocation limit, without claiming steric overlap, and feeds
the existing p21 message and translation.

Compare a TGFBR1 pulse with FOXO3 nuclear or exported. Free FOXO3
is the limiting partner once the trimer accumulates. Catalase
induction, the CAV1 promoter and MyoD cooperation see less of it,
and the SERPINE1 promoter sees less free trimer. Follow p21 to
PSME3. Each complex keeps one FOXO3, two SMAD3 with four
phosphates and one SMAD4, on or off the template. Implemented, not run.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac
from runs.contributions import l07_noc2l as p, transcription as tx
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l04_foxo3 import foxo3
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_smad7_pai import trimer
from runs.nuclear_inventory import cell, nucleus


class FoxoSmadContact(SkaPairing):
    source = (
        "PMID 15084259 for the complex only. Assume 1 T encounter at unit "
        "partners and 2 T residence. The trimer and FOXO3 return intact."
    )


complex_ = cell.stock(nucleus, "foxo3_smad3_smad4_trimer", U)
occupied = cell.stock(nucleus, "cdkn1a_foxo3_smad3_smad4", U)
parts: tuple[Component, ...] = (
    FoxoSmadContact(first=trimer, second=foxo3, pair=complex_).named("l07_foxo3_smad3_contact"),
    RemodelerAccess(pool=complex_).named("l07_foxo3_smad3_access"),
    p.P21Site(free=complex_, vacant=p.vacant, bound=occupied, opened=ac.opened,
              closed=ac.closed).named("l07_cdkn1a_foxo3_smad3_contact"),
    p.P21Output(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                available=occupied, message=p.message).named("l07_cdkn1a_foxo3_smad3_output"),
)
start: dict[Stock, Quantity] = {complex_: 0 * U, occupied: 0 * U}
