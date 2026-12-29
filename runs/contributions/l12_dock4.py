"""Q8N1I0, PMID 18459162 supports DOCK4 binding PIP3 and
PMC2725732 supports local Rac1 activation. Select a membrane
recruitment pulse with permissive accessory partners. Vary DOCK4
at fixed lipid production. Compare ARAP1 access and Rac effector
capture. Both membrane forms hold one PIP3 and DOCK4, only the
intermediate additionally holds a nucleotide-free RAC1.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l06_tek import pip3
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_cyclase import gdp, gtp
from runs.contributions.l11_armus import rac
from runs.contributions.l12_dock9 import NucleotideExchange
from runs.contributions.l12_kalrn import inactive
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Dock4Membrane(BAF45Binding):
    source = (
        "Assume 1:1 recruitment at 1/(U T), 2 T mean membrane "
        "residence and protection of lipid until release."
    )


class Dock4Switch(NucleotideExchange):
    source = (
        "Transfer DOCK9 two-stage exchange to RAC1. Assume two "
        "0.5 T delays at unit partners and negligible soluble GEF "
        "activity. GDP exits on capture, GTP loading releases RAC1."
    )


free, membrane, held = states = tuple(
    cell.stock(cytosol, name, U) for name in
    ("free_dock4", "pip3_dock4", "pip3_dock4_nucleotide_free_rac1")
)
parts: tuple[Component, ...] = (
    Dock4Membrane(scaffold=pip3, partner=free, assembled=membrane),
    Dock4Switch(enzyme=membrane, resting=inactive, bound=held, donor=gtp, released=gdp, active=rac),
    Access(pool=free).named("free_dock4_access"),
    synthesis(free, 0 * U / T, source="Optional DOCK4 supply."),
    degradation(free, 0.1 / T, source="Borrow DOCK9 free lifetime 10 T."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
