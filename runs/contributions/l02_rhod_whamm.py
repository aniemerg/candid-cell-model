"""UPB-O00212-Q8TF30. RhoD-GTP holds WHAMM, and that form nucleates
through Arp2/3 while leaving the Rab1A tubule route.

PMID 23087206 (Gad et al. 2012, Mol Biol Cell; human cells): RhoD
binds WHAMM and the related FILIP1; WHAMM binds the Arp2/3 complex
and acts downstream of RhoD in regulating cytoskeletal dynamics;
silencing either RhoD or WHAMM increases attachment and decreases
migration, and RhoD is proposed to coordinate Arp2/3-dependent and
filamin-A-dependent mechanisms. PMID 18614018 is the WHAMM
identification already used by l12_whamm and l12_whamm_arp, and
PMID 23027905 is the Rab1 recruitment work cited there.

Coded here: one active endosomal RhoD-GTP of l11_rhod holds one free
WHAMM of l12_whamm, and the pair nucleates on filament sides with
the same class and rates l12_whamm_arp gives free WHAMM, so the two
activator pools compete for one Arp2/3 complex pool. A WHAMM on RhoD
is not available for Rab1A tubule recruitment or lattice tethering,
and a RhoD-GTP holding WHAMM is outside the DIAPH2 activation gate
of l11_rhod and its own hydrolysis until the pair comes apart. The
RhoD-GTP pool now has an allocation policy, added with its owner.

Assumed: one WHAMM per RhoD-GTP with the 1/(U T) encounter and 2 T
residence this cell borrows for such contacts, GTP protected while
held, and equal nucleation efficiency for the bound and free forms,
since no rate was measured for either. Whether RhoD relieves the
Rab1 suppression of nucleation is not established and is not claimed.
Not coded: the FILIP1 arm and its filamin A link, which would need a
FILIP1 stock this cell does not have; unknown here, not zero. Cell
attachment and migration are not stocks. Hepatocyte RHOD half-lives
22.02 and 20.379 h (PMID 29449567, Data 2 row 7343) are whole-cell
values and are not mapped to T; RhoD stays the finite pulse l11_rhod
supplies, with no loss added here.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_cdgap import arp, filament
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_rhod import loaded
from runs.contributions.l12_whamm import free
from runs.contributions.l12_whamm_arp import WhammNucleation
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class RhodWhammPair(SkaPairing):
    source = (
        "PMID 23087206 RhoD binding WHAMM in human cells. Assume one "
        "WHAMM per RhoD-GTP, 1/(U T) encounter and 2 T residence, the "
        "l01_ska2 values. No affinity reported. The nucleotide is "
        "taken as protected while the pair holds."
    )


bound = cell.stock(cytosol, "rhod_gtp_whamm", U)
parts: tuple[Component, ...] = (
    Access(pool=bound).named("l02_rhod_whamm_access"),
    RhodWhammPair(first=loaded, second=free, pair=bound).named("l02_rhod_whamm_pairing"),
    WhammNucleation(signal=bound, sides=filament, mobile=arp.free,
                    bound=arp.bound).named("l02_rhod_whamm_nucleation"),
)
# The pair counts one RhoD with its GTP and one WHAMM. Vary RhoD at
# matched WHAMM and compare Arp2/3 on sides and Rab1A tubule WHAMM.
start: dict[Stock, Quantity] = {bound: 0 * U}
