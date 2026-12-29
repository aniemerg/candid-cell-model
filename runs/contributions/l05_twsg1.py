"""Q9GZX9 TWSG1 (twisted gastrulation). A soluble binder of mature
TGF-beta1 and BMP2 outside the cell.

Supplied record: GO:0050431 and GO:0030511, both IDA from PMID
17164348 (activated human T cells), TWSG1 binds TGF-beta and raises
TGF-beta receptor signaling there. Wider literature, not in the
record: Oelgeschlaeger et al., Nature 2000 and later vertebrate work
show direct binding of BMP2 and BMP4 by Tsg, which alone restrains
BMP signaling and with chordin and tolloid can also promote it. The
protein is secreted and this cell does not make it, so it arrives as
an outside pulse, off by default.

Recruited partners and second steps: (1) mature TGF-beta1 dimer of
l09_dcn_mmp7, drawn from the pool that decorin, CILP and syndecan-2
retain, so less ligand returns to those matrix stores. (2) outside
BMP2 of l06_sostdc1, drawn from the pool that assembles ALK3 units,
so less SMAD1 marking, DLX5 and SP7 downstream, in competition with
noggin, SOSTDC1, GREM1 and soluble hemojuvelin. Vary a TWSG1 pulse at
fixed ligands and compare decorin-bound TGF-beta1 and BMP2 receptor
units. One ligand dimer per TWSG1, ligand conserved over free and
all held forms.

Sign caveat: the cell has no receptor step for this mature
TGF-beta1 pool, so the reported gain in TGF-beta signaling cannot be
shown and is not claimed. Whether TWSG1-bound TGF-beta1 stays
receptor competent is unknown. No chordin or tolloid is present, so
only the restraining BMP limit appears. Assumed: 1/(U T) capture and
1/T release for both ligands, the l02_cilp scale, no measured
affinity, and 20 T clearance of free TWSG1. Illustrative, not a
prediction.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_cilp import DiscRetention
from runs.contributions.l06_sostdc1 import bmp2
from runs.contributions.l09_dcn_mmp7 import ligand as tgfb1
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class TwistedHold(DiscRetention):
    source = (
        "PMID 17164348 for TGF-beta1; Oelgeschlaeger et al. 2000 for "
        "BMP. One ligand dimer per TWSG1. Assumed 1/(U T) capture and "
        "1/T release, uncalibrated."
    )


# Outside states indexed at the cytosolic interface, as for the ligands.
free = cell.stock(cytosol, "twsg1_outside", U)
held_tgfb1 = cell.stock(cytosol, "twsg1_tgfb1", U)
held_bmp2 = cell.stock(cytosol, "twsg1_bmp2", U)
parts: tuple[Component, ...] = (
    TwistedHold(core=free, partner=tgfb1, bound=held_tgfb1, off=1 / T).named("l05_twsg1_tgfb1"),
    TwistedHold(core=free, partner=bmp2, bound=held_bmp2, off=1 / T).named("l05_twsg1_bmp2"),
    # Both captures and clearance draw on free TWSG1.
    Access(pool=free).named("l05_twsg1_outside_access"),
    synthesis(free, 0 * U / T, source="Optional outside pulse of unknown origin. No source in this cell."),
    degradation(free, 0.05 / T, source="Assume 20 T extracellular clearance of free protein."),
)
start: dict[Stock, Quantity] = {free: 0 * U, held_tgfb1: 0 * U, held_bmp2: 0 * U}
