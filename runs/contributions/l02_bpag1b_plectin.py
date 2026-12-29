"""Muscle BPAG1-b (DST, Q03001) is held by plectin (Q15149) or by
alpha-actinin-2, and lasts longer when held.

PMID 19932097 (Steiner-Champliaud 2010, mouse and human striated
muscle with binding assays): BPAG1-b forms complexes with plectin
and with alpha-actinin-2. Its amino terminus, which contains the
actin-binding domain, binds the amino terminus of each. It sits
mainly at Z-discs beside desmin, and BPAG1-b protein is lower in
plectin-null muscle. No affinity or rate.

Consequence. A supplied muscle BPAG1-b cohort reversibly pairs with
the intermediate-filament plectin unit of l12_linc or with the
peripheral ACTN2 dimer of l12_actn2. Free BPAG1-b is lost faster
than either paired form persists, which reproduces the direction of
the plectin-null result. Other routes changed: a plectin unit held
by BPAG1-b is not free for nesprin-3 nodes, ankyrin G or mitotic
release, and a held ACTN2 dimer is not free to open on PIP2 for
titin Zr7, or for NRAP, MYOZ1 or SCF-FBXL22. Compare free BPAG1-b,
LINC-linked plectin and titin-anchored ACTN2 at matched supply as
plectin varies.

Assumed: one partner at a time on the shared amino terminus, equal
unit encounters with 2 T residences, a 5 T free lifetime, and no
loss while paired. This is the muscle isoform, separate from the
epidermal BP230 of l12_dst. The hepatocyte PLEC half-life in the
packet (PMID 29449567, about 62 h) is not mapped to T and no
plectin loss is added. Supply is zero by default. Implemented
without execution.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_actn2 import dimer as actn2
from runs.contributions.l12_linc import mobile as plectin
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Bpag1bPlectin(SkaPairing):
    source = (
        "PMID 19932097 amino-terminal contact. Borrowed 1/(U T) "
        "encounter and 2 T residence. One BPAG1-b per plectin unit."
    )


class Bpag1bActinin(SkaPairing):
    source = (
        "PMID 19932097 amino-terminal contact with alpha-actinin-2. "
        "Borrowed 1/(U T) encounter and 2 T residence. One BPAG1-b "
        "per dimer end."
    )


free, on_plectin, on_actinin = states = tuple(cell.stock(cytosol, name, U) for name in (
    "muscle_bpag1b", "bpag1b_if_plectin", "bpag1b_actn2_dimer",
))
parts: tuple[Component, ...] = (
    synthesis(free, 0 * U / T, source="Optional striated muscle BPAG1-b cohort."),
    degradation(free, 0.2 / T, source="Assumed 5 T lifetime of unpaired BPAG1-b."),
    Access(pool=free).named("l02b_muscle_bpag1b_access"),
    Bpag1bPlectin(first=free, second=plectin, pair=on_plectin).named("l02b_bpag1b_plectin"),
    Bpag1bActinin(first=free, second=actn2, pair=on_actinin).named("l02b_bpag1b_actn2"),
)
# Each paired state counts one BPAG1-b and one partner unit.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
