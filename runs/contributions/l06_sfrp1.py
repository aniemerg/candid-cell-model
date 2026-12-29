"""Q8N474. At matched secreted WNT3A vary secreted SFRP1 and compare
the ligand left for FZD and LRP6 assembly, for GPC3 retention and
for NOTUM. SFRP1 holds one WNT through its cysteine-rich domain, the
fold it shares with Frizzled, and gives it back intact on release.
Held WNT3A counts in the secreted ligand and acyl totals and in no
receptor-accessible pool. SFRP1 also binds Frizzled itself, a
physical interaction with no agreed consequence, so that pairing is
left out, which is an unknown and not a zero.
Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_nrxn2 import TransContact
from runs.contributions.l03_porcn import outside
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class WntSequestration(TransContact):
    source = (
        "PMID 10347172 (Bafico 1999, transfected cells and binding "
        "assays) FRP binds WNT ligand and also Frizzled, and blocks "
        "WNT signaling. Wawrzak 2007 Biochem Biophys Res Commun "
        "358:1119 (purified proteins, as recalled) WNT3A binds SFRP1 "
        "in the nanomolar range. No rate is taken from either. "
        "Assumed 1:1, 1/(U T) capture on the same scale as GPC3 and "
        "NOTUM, and 2 T residence from the borrowed contact class. "
        "WNT3A stands for the WNT family here. The other external "
        "WNT stocks are not coupled yet."
    )


# Owned here: secreted SFRP1 and its WNT3A-held form. Secreted WNT3A
# keeps its owner (l03_porcn) and its one policy (the l10_gpc3 share).
free = cell.stock(cytosol, "secreted_sfrp1", U)
held = cell.stock(cytosol, "sfrp1_wnt3a", U)
parts: tuple[Component, ...] = (
    WntSequestration(receptor=free, sites=outside, occupied=held).named("l06_sfrp1_wnt3a_sequestration"),
    Access(pool=free).named("l06_sfrp1_free_access"),
    synthesis(free, 0 * U / T, source="Optional SFRP1 secretion. No Translation makes it yet."),
    degradation(free, 0.05 / T, source="Assume 20 T extracellular lifetime. Held form protected."),
)
start: dict[Stock, Quantity] = {free: 0 * U, held: 0 * U}
