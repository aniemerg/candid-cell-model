"""GP-Q9NZ45-0051604. MitoNEET hands its [2Fe-2S] to apo ferredoxin.

PMID 21788481 (Zuris, Nechushtai, Jennings and colleagues 2011,
abstract read; human mitoNEET in vitro and in HEK293 cells): facile
cluster transfer runs from oxidized mNT to apo-ferredoxin, it is
unidirectional, it proceeds to completion, and its second-order rate
is comparable to known iron-sulfur transfer proteins. The single
His87 ligand is required: the H87C mutant neither transfers to apo-Fd
nor delivers iron to mitochondria in cells, while the equally stable
K55E mutant still transfers. Pioglitazone blocks the transfer.

l01_cisd1 loads outer membrane CISD1 sites from the transferable
[2Fe-2S] pool and l03_cisd1_prkn now gives loaded sites a Parkin and
USP30 fate, but the cluster itself had no recipient, so loading was a
dead end. Here a loaded site hands its cluster to apo FDX1 or apo FDX2
of l03_cisd3 and returns to the apo pool that l01_cisd1 fills again.

Another component sees mitoNEET become a cluster source for the same
ferredoxins that MiNT serves in l03_cisd3. FDX1 reaches LIAS, CYP11A1
and CYP27A1; FDX2 reaches FDXR, aconitase maturation and NDUFS7. A
transferring site is also a site that is no longer loaded, so each
transfer frees CISD1 for reloading and draws again on the early ISC
[2Fe-2S] pool shared with METTL17, MOCS1 and NDUFV2.

Limits. The reported rate is given only as comparable to other
transfer proteins, so the MiNT coefficient of l03_cisd3 is borrowed
instead. The His87 requirement and the pioglitazone block are not
resolved: one site state, no drug and no mutant. The apo cohorts and
the loaded CISD1 pool all start empty, so the default cell is
unchanged. Implemented, not executed.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_cisd1 import apo, holo
from runs.contributions.l03_cisd3 import MintTransfer, apo1, apo2
from runs.contributions.l03_star import fdx1
from runs.contributions.l06_fdxr import oxidized


class NeetTransfer(MintTransfer):
    source = (
        "PMID 21788481 for the direction, the completion and a rate "
        "only called comparable to known transfer proteins, so borrow "
        "the 0.5/(U T) per occupied site of MiNT in l03_cisd3. One "
        "cluster per site, FDX2 counted as oxidized on receipt as "
        "there, and the emptied site returns to the apo pool of "
        "l01_cisd1 for reloading."
    )


parts: tuple[Component, ...] = (
    NeetTransfer(donor=holo, remainder=apo, apo=apo1,
                 holo=fdx1).named("l03_cisd1_transfer_to_fdx1"),
    NeetTransfer(donor=holo, remainder=apo, apo=apo2,
                 holo=oxidized).named("l03_cisd1_transfer_to_fdx2"),
)
# Loaded and apo CISD1 keep their policies in l03_cisd1_prkn, the apo
# ferredoxin cohorts theirs in l03_cisd3. Illustrative: load a CISD1
# cohort, pulse apo FDX2 and compare ACO2 maturation with MiNT absent.
start: dict[Stock, Quantity] = {}
